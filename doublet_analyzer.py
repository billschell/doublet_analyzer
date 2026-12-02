#!/usr/bin/env python3
"""Doublet antenna system analyzer.

Models a center-fed doublet at a configurable height (10-100 ft) over real
ground using NEC2 (the ``nec2c`` executable, run via subprocess), transforms
the feedpoint impedance through a ladder-line feeder and balun, and reports
per-band SWR, loss, and efficiency as text tables and matplotlib plots.

This is a Python conversion of the original React "Doublet Antenna Analyzer";
the analytical dipole impedance approximation has been replaced with a real
NEC2 model over Sommerfeld-Norton ground, while the transmission line
transformation and tuner-loss logic are carried over unchanged.
"""
from __future__ import annotations

import argparse
import cmath
import dataclasses
import enum
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from collections.abc import Callable

import matplotlib.colors
import matplotlib.pyplot as plt
import matplotlib.ticker

SPEED_OF_LIGHT_M_S = 299_792_458.0
FEET_TO_METERS = 0.3048
COPPER_CONDUCTIVITY_S_PER_M = 5.8e7
SWR_LIMIT = 10.0          # default; the UIs expose a 1-30 slider
MIN_SWR_LIMIT = 1.0
MAX_SWR_LIMIT = 30.0
SWR_CLAMP = 999.0
MIN_TUNER_RESISTANCE_OHMS = 15.0
TUNER_REFERENCE_OHMS = 50.0
# impedance extremes at the balun that stress a real (non-ideal) balun:
# high |Z| means voltage/core-flux stress, low R means current heating
BALUN_STRESS_MAX_Z_OHMS = 2000.0
BALUN_STRESS_MIN_R_OHMS = 10.0
FEED_IMPEDANCES = (300.0, 450.0, 600.0)
BALUN_RATIOS = (1, 2, 4, 6, 9)
MIN_HEIGHT_FT = 10.0
MAX_HEIGHT_FT = 100.0


class JudgeAt(enum.Enum):
    """Which in-band frequencies decide whether a band passes.

    The tuner is retuned whenever the operator changes frequency, so the
    usual question is whether it matches efficiently where the operator
    transmits: each band's CW / digital or phone frequency
    (``Band.cw_mhz`` / ``Band.phone_mhz``). ``BAND`` instead requires the
    low edge, center, and high edge to pass.
    """

    CW = "cw"
    PHONE = "phone"
    BOTH = "both"
    BAND = "band"

    @property
    def label(self) -> str:
        """Short name for a control, e.g. 'CW + Phone'."""
        return _JUDGE_AT_LABELS[self]

    @property
    def phrase(self) -> str:
        """Wording for sentences, e.g. 'pass at CW + phone'."""
        return _JUDGE_AT_PHRASES[self]


_JUDGE_AT_LABELS = {
    JudgeAt.CW: "CW / Digital",
    JudgeAt.PHONE: "Phone",
    JudgeAt.BOTH: "CW + Phone",
    JudgeAt.BAND: "Whole Band",
}
_JUDGE_AT_PHRASES = {
    JudgeAt.CW: "at CW / digital",
    JudgeAt.PHONE: "at phone",
    JudgeAt.BOTH: "at CW + phone",
    JudgeAt.BAND: "across the whole band",
}
DEFAULT_JUDGE_AT = JudgeAt.BOTH


@dataclasses.dataclass(frozen=True)
class Band:
    """One amateur band: US allocation edges plus typical operating frequencies.

    ``cw_mhz`` is a typical CW / digital frequency and ``phone_mhz`` a
    typical SSB frequency (None where the band has no phone allocation).
    """

    name: str
    center_mhz: float
    low_mhz: float
    high_mhz: float
    cw_mhz: float
    phone_mhz: float | None

    @property
    def sample_freqs(self) -> tuple[float, ...]:
        """Every frequency NEC2 evaluates for this band, ascending.

        The union of the edges, center, and operating frequencies, so any
        JudgeAt choice can be applied without re-running NEC2.
        """
        operating_freqs = ((self.cw_mhz,) if self.phone_mhz is None
                           else (self.cw_mhz, self.phone_mhz))
        return tuple(sorted({self.low_mhz, self.center_mhz, self.high_mhz,
                             *operating_freqs}))

    def judged_freqs(self, judge_at: JudgeAt) -> tuple[float, ...]:
        """The frequencies that decide pass/fail under ``judge_at``, ascending.

        A band with no phone allocation is judged at its CW frequency.
        """
        phone_mhz = self.cw_mhz if self.phone_mhz is None else self.phone_mhz
        if judge_at is JudgeAt.CW:
            return (self.cw_mhz,)
        if judge_at is JudgeAt.PHONE:
            return (phone_mhz,)
        if judge_at is JudgeAt.BOTH:
            return tuple(sorted({self.cw_mhz, phone_mhz}))
        return (self.low_mhz, self.center_mhz, self.high_mhz)


BANDS = (
    Band("160m", 1.9, 1.8, 2.0, cw_mhz=1.820, phone_mhz=1.900),
    Band("80m", 3.75, 3.5, 4.0, cw_mhz=3.550, phone_mhz=3.850),
    Band("40m", 7.15, 7.0, 7.3, cw_mhz=7.040, phone_mhz=7.200),
    Band("30m", 10.125, 10.1, 10.15, cw_mhz=10.120, phone_mhz=None),
    Band("20m", 14.175, 14.0, 14.35, cw_mhz=14.040, phone_mhz=14.250),
    Band("17m", 18.118, 18.068, 18.168, cw_mhz=18.085, phone_mhz=18.140),
    Band("15m", 21.225, 21.0, 21.45, cw_mhz=21.050, phone_mhz=21.350),
    Band("12m", 24.94, 24.89, 24.99, cw_mhz=24.905, phone_mhz=24.960),
    Band("10m", 28.85, 28.0, 29.7, cw_mhz=28.050, phone_mhz=28.400),
    Band("6m", 52.0, 50.0, 54.0, cw_mhz=50.090, phone_mhz=50.150),
)

HIGHEST_FREQ_MHZ = max(band.high_mhz for band in BANDS)

# The startup configuration is the ZS6BKW / G0GSF doublet; these are the
# bands it is rated for that also pass under the default CW + phone judging
# (10m is on the maker's list but fails at its CW frequency, 28.050 MHz).
ZS6BKW_RATED_BANDS = ("40m", "20m", "17m", "12m")


def band_sample_freqs() -> list[float]:
    """All NEC2 evaluation frequencies: every band's sample_freqs, in band order."""
    return [freq for band in BANDS for freq in band.sample_freqs]


def group_impedances_by_band(
        impedances: list[complex]) -> list[tuple[tuple[float, complex], ...]]:
    """Pair a flat band_sample_freqs()-ordered impedance list back per band."""
    grouped: list[tuple[tuple[float, complex], ...]] = []
    next_index = 0
    for band in BANDS:
        sample_count = len(band.sample_freqs)
        band_samples = tuple(
            (freq, impedances[next_index + offset])
            for offset, freq in enumerate(band.sample_freqs))
        next_index += sample_count
        grouped.append(band_samples)
    return grouped


def main() -> int:
    args = _parse_args()
    plt.switch_backend("Agg")
    nec2c_path = resolve_nec2c(args.nec2c)
    if nec2c_path is None:
        print(f"error: nec2c executable not found ({args.nec2c!r}); "
              "install it with: sudo apt install nec2c", file=sys.stderr)
        return 1

    ground = GroundParameters(args.ground_epsilon, args.ground_sigma)
    nec_model = Nec2DoubletModel(
        antenna_length_ft=args.antenna_length,
        ground=ground,
        wire_radius_m=args.wire_radius_mm / 1000.0,
        nec2c_path=nec2c_path,
    )
    feed_line = LadderLine(characteristic_z_ohms=args.z0, length_ft=args.feed_length)
    analyzer = DoubletSystemAnalyzer(nec_model, feed_line, args.balun,
                                     args.max_swr, args.judge_at)

    print_configuration(args, ground)
    print(f"\nRunning NEC2 model at {args.height:.0f} ft height ...")
    results = analyzer.analyze(args.height)
    print_band_table(results)
    print_summary(results)

    plotter = AnalysisPlotter(args.output_dir, _config_label(args))
    plotter.plot_swr_bars(results, args.balun)
    plotter.plot_efficiency_bars(results)
    plotter.plot_swr_heatmap(results, feed_line, args.balun, args.feed_length)

    print("\nComputing radiation patterns ...")
    center_freqs = [band.center_mhz for band in BANDS]
    patterns = nec_model.radiation_patterns(args.height, center_freqs)
    print_pattern_table(patterns)
    plotter.plot_patterns(patterns)

    if not args.no_height_sweep:
        sweep_heights = [float(height) for height in
                         range(int(MIN_HEIGHT_FT), int(MAX_HEIGHT_FT) + 1, 5)]
        print(f"\nSweeping antenna height {MIN_HEIGHT_FT:.0f}-{MAX_HEIGHT_FT:.0f} ft "
              f"({len(sweep_heights)} NEC2 runs) ...")
        sweep_results = [analyzer.analyze(height) for height in sweep_heights]
        print_height_sweep_table(sweep_heights, sweep_results)
        plotter.plot_height_sweep(sweep_heights, sweep_results, args.height)

    if args.optimize:
        print("\nOptimizing antenna/feed line lengths (this runs NEC2 once per "
              "antenna length) ...")

        def feedpoint_supplier(antenna_length_ft: float) -> list[complex]:
            trial_model = Nec2DoubletModel(
                antenna_length_ft=antenna_length_ft,
                ground=ground,
                wire_radius_m=args.wire_radius_mm / 1000.0,
                nec2c_path=nec2c_path,
            )
            return trial_model.feedpoint_impedances(args.height,
                                                    band_sample_freqs())

        optimizer = ConfigurationOptimizer(feedpoint_supplier, args.balun,
                                           max_swr=args.max_swr,
                                           required_band_names=args.bands,
                                           judge_at=args.judge_at)
        best_configs = optimizer.find_best_configs()
        print_best_configs(best_configs, args.judge_at)

    print(f"\nPlots written to {args.output_dir}/")
    return 0


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Analyze a ladder-line-fed doublet with NEC2 ground modeling.")
    # defaults are the ZS6BKW / G0GSF multiband doublet, a published design
    # this model reproduces
    parser.add_argument("--antenna-length", type=float, default=92.0,
                        help="total doublet length in feet (default 92, ZS6BKW)")
    parser.add_argument("--feed-length", type=float, default=40.0,
                        help="ladder line length in feet (default 40, ZS6BKW)")
    parser.add_argument("--z0", type=float, default=450.0,
                        choices=FEED_IMPEDANCES,
                        help="ladder line characteristic impedance (default 450)")
    parser.add_argument("--balun", type=int, default=1, choices=BALUN_RATIOS,
                        help="balun impedance ratio N:1 at the tuner (default 1)")
    parser.add_argument("--height", type=height_feet, default=40.0,
                        help=f"antenna height in feet, {MIN_HEIGHT_FT:.0f}-"
                             f"{MAX_HEIGHT_FT:.0f} (default 40)")
    parser.add_argument("--max-swr", type=swr_limit_value, default=SWR_LIMIT,
                        help="maximum acceptable SWR for a band to pass, "
                             f"{MIN_SWR_LIMIT:g}-{MAX_SWR_LIMIT:g} "
                             f"(default {SWR_LIMIT:g})")
    parser.add_argument("--judge-at", type=JudgeAt, default=DEFAULT_JUDGE_AT,
                        metavar="{" + ",".join(mode.value for mode in JudgeAt) + "}",
                        help="frequencies that decide whether a band passes: "
                             "cw (CW/digital), phone, both (default), or band "
                             "(low edge, center, and high edge)")
    parser.add_argument("--ground-epsilon", type=float, default=13.0,
                        help="ground relative permittivity (default 13, average soil)")
    parser.add_argument("--ground-sigma", type=float, default=0.005,
                        help="ground conductivity in S/m (default 0.005, average soil)")
    parser.add_argument("--wire-radius-mm", type=float, default=1.0,
                        help="antenna wire radius in mm (default 1.0, ~#12 AWG)")
    parser.add_argument("--no-height-sweep", action="store_true",
                        help="skip the 10-100 ft height sweep table and plot")
    parser.add_argument("--optimize", action="store_true",
                        help="sweep antenna/feed lengths for all-band configurations")
    parser.add_argument("--bands", type=band_names_argument, default=None,
                        help="comma-separated bands that must pass in the "
                             "optimizer, e.g. 40m,30m,20m (default: all)")
    parser.add_argument("--output-dir", type=Path, default=Path("plots"),
                        help="directory for PNG plots (default ./plots)")
    parser.add_argument("--nec2c", default="nec2c",
                        help="path to the nec2c executable")
    return parser.parse_args()


def height_feet(text: str) -> float:
    height = float(text)
    if not MIN_HEIGHT_FT <= height <= MAX_HEIGHT_FT:
        raise argparse.ArgumentTypeError(
            f"height must be between {MIN_HEIGHT_FT:.0f} and {MAX_HEIGHT_FT:.0f} feet")
    return height


def swr_limit_value(text: str) -> float:
    swr_limit = float(text)
    if not MIN_SWR_LIMIT <= swr_limit <= MAX_SWR_LIMIT:
        raise argparse.ArgumentTypeError(
            f"max SWR must be between {MIN_SWR_LIMIT:g} and {MAX_SWR_LIMIT:g}")
    return swr_limit


def parse_band_names(text: str) -> tuple[str, ...]:
    """Parse a comma-separated band list ('40m,20m') into canonical order."""
    requested = {name.strip().lower() for name in text.split(",") if name.strip()}
    known = {band.name.lower(): band.name for band in BANDS}
    unknown = sorted(requested - set(known))
    if unknown:
        valid = ", ".join(band.name for band in BANDS)
        raise ValueError(f"unknown band(s) {', '.join(unknown)}; "
                         f"valid bands: {valid}")
    if not requested:
        raise ValueError("at least one band is required")
    return tuple(band.name for band in BANDS if band.name.lower() in requested)


def band_names_argument(text: str) -> tuple[str, ...]:
    try:
        return parse_band_names(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def resolve_nec2c(requested_path: str) -> str | None:
    resolved = shutil.which(requested_path)
    if resolved is None and requested_path == "nec2c":
        resolved = shutil.which("/usr/bin/nec2c")
    return resolved


def _config_label(args: argparse.Namespace) -> str:
    return (f"{args.antenna_length:.0f} ft doublet at {args.height:.0f} ft, "
            f"{args.feed_length:.0f} ft of {args.z0:.0f} Ω line, "
            f"{args.balun}:1 balun, judged {args.judge_at.phrase}")


# ─── NEC2 antenna model ──────────────────────────────────────────────────────

@dataclasses.dataclass(frozen=True)
class GroundParameters:
    """Real-ground electrical parameters for the NEC2 GN card."""

    relative_permittivity: float = 13.0
    conductivity_s_per_m: float = 0.005


GROUND_PRESETS = {
    "Poor": GroundParameters(5.0, 0.001),
    "Average": GroundParameters(13.0, 0.005),
    "Good": GroundParameters(20.0, 0.0303),
}


class Nec2DoubletModel:
    """Center-fed horizontal doublet over Sommerfeld-Norton ground, via nec2c.

    Builds a NEC2 card deck for the wire at a given height, runs the nec2c
    executable in a temporary directory, and parses the feedpoint impedance
    from the "ANTENNA INPUT PARAMETERS" sections of the output.
    """

    _SCI_FLOAT_PATTERN = re.compile(r"[-+]?\d+\.\d+E[+-]\d+")

    def __init__(self, antenna_length_ft: float, ground: GroundParameters,
                 wire_radius_m: float = 0.001, nec2c_path: str = "nec2c") -> None:
        self.antenna_length_ft = antenna_length_ft
        self.ground = ground
        self.wire_radius_m = wire_radius_m
        self.nec2c_path = nec2c_path

    PATTERN_STEP_DEG = 5.0

    def feedpoint_impedances(self, height_ft: float,
                             freqs_mhz: list[float]) -> list[complex]:
        """Feedpoint impedance at each frequency for the doublet at height_ft."""
        deck_text = self._build_deck(height_ft, freqs_mhz)
        output_text = self._run_nec2c(deck_text)
        return self._parse_impedances(output_text, expected_count=len(freqs_mhz))

    def radiation_patterns(self, height_ft: float,
                           freqs_mhz: list[float]) -> list[RadiationPattern]:
        """Upper-hemisphere total-gain pattern at each frequency."""
        deck_text = self._build_pattern_deck(height_ft, freqs_mhz)
        output_text = self._run_nec2c(deck_text)
        return self._parse_patterns(output_text, freqs_mhz)

    def _build_deck(self, height_ft: float, freqs_mhz: list[float]) -> str:
        cards = self._geometry_cards(height_ft)
        for freq_mhz in freqs_mhz:
            cards.append(f"FR 0 1 0 0 {freq_mhz:.4f} 0")
            cards.append("XQ")
        cards.append("EN")
        return "\n".join(cards) + "\n"

    def _build_pattern_deck(self, height_ft: float,
                            freqs_mhz: list[float]) -> str:
        theta_count = int(90.0 / self.PATTERN_STEP_DEG) + 1
        phi_count = int(360.0 / self.PATTERN_STEP_DEG)
        cards = self._geometry_cards(height_ft)
        for freq_mhz in freqs_mhz:
            cards.append(f"FR 0 1 0 0 {freq_mhz:.4f} 0")
            # RP triggers execution; XNDA=1000 prints vertical/horizontal/
            # total power gain in dB
            cards.append(f"RP 0 {theta_count} {phi_count} 1000 0. 0."
                         f" {self.PATTERN_STEP_DEG:.1f} {self.PATTERN_STEP_DEG:.1f}")
        cards.append("EN")
        return "\n".join(cards) + "\n"

    def _geometry_cards(self, height_ft: float) -> list[str]:
        half_length_m = self.antenna_length_ft * FEET_TO_METERS / 2.0
        height_m = height_ft * FEET_TO_METERS
        segment_count = self._segment_count()
        feed_segment = (segment_count + 1) // 2
        return [
            f"CM Doublet {self.antenna_length_ft:.1f} ft at {height_ft:.1f} ft"
            " over real ground",
            "CE",
            f"GW 1 {segment_count} {-half_length_m:.4f} 0.0 {height_m:.4f}"
            f" {half_length_m:.4f} 0.0 {height_m:.4f} {self.wire_radius_m:.5f}",
            "GE 1",
            f"LD 5 1 0 0 {COPPER_CONDUCTIVITY_S_PER_M:.4E}",
            f"GN 2 0 0 0 {self.ground.relative_permittivity:.3f}"
            f" {self.ground.conductivity_s_per_m:.5f}",
            f"EX 0 1 {feed_segment} 0 1.0 0.0",
        ]

    def _segment_count(self) -> int:
        """Odd segment count sized so segments stay under λ/40 on the highest band."""
        length_m = self.antenna_length_ft * FEET_TO_METERS
        shortest_wavelength_m = SPEED_OF_LIGHT_M_S / (HIGHEST_FREQ_MHZ * 1e6)
        target_segment_m = shortest_wavelength_m / 40.0
        count = max(11, math.ceil(length_m / target_segment_m))
        count = min(count, 301)
        if count % 2 == 0:
            count += 1
        return count

    def _run_nec2c(self, deck_text: str) -> str:
        with tempfile.TemporaryDirectory(prefix="nec2c-") as work_dir:
            input_path = Path(work_dir) / "antenna.nec"
            output_path = Path(work_dir) / "antenna.out"
            input_path.write_text(deck_text)
            try:
                completed = subprocess.run(
                    [self.nec2c_path, "-i", str(input_path), "-o", str(output_path)],
                    capture_output=True, text=True, timeout=120)
            except (OSError, subprocess.TimeoutExpired) as exc:
                raise RuntimeError(f"failed to run nec2c: {exc}") from exc
            if completed.returncode != 0:
                raise RuntimeError(
                    f"nec2c exited with status {completed.returncode}:\n"
                    f"{completed.stderr or completed.stdout}")
            if not output_path.exists():
                raise RuntimeError("nec2c produced no output file")
            return output_path.read_text()

    def _parse_impedances(self, output_text: str, expected_count: int) -> list[complex]:
        impedances: list[complex] = []
        lines = output_text.splitlines()
        for line_index, line in enumerate(lines):
            if "ANTENNA INPUT PARAMETERS" not in line:
                continue
            for data_line in lines[line_index + 1:line_index + 8]:
                numbers = self._SCI_FLOAT_PATTERN.findall(data_line)
                if len(numbers) >= 9:
                    resistance = float(numbers[4])
                    reactance = float(numbers[5])
                    impedances.append(complex(resistance, reactance))
                    break
        if len(impedances) != expected_count:
            raise RuntimeError(
                f"expected {expected_count} impedance results from nec2c, "
                f"parsed {len(impedances)}")
        return impedances

    _PATTERN_ROW_PATTERN = re.compile(
        r"^\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)"
        r"\s+(-?\d+\.\d+)")

    def _parse_patterns(self, output_text: str,
                        freqs_mhz: list[float]) -> list[RadiationPattern]:
        theta_count = int(90.0 / self.PATTERN_STEP_DEG) + 1
        phi_count = int(360.0 / self.PATTERN_STEP_DEG)
        grids: list[list[list[float | None]]] = []
        current_grid: list[list[float | None]] | None = None

        for line in output_text.splitlines():
            if "RADIATION PATTERNS" in line:
                current_grid = [[None] * phi_count for _ in range(theta_count)]
                grids.append(current_grid)
                continue
            if current_grid is None:
                continue
            row_match = self._PATTERN_ROW_PATTERN.match(line)
            if row_match is None:
                continue
            theta_deg = float(row_match.group(1))
            phi_deg = float(row_match.group(2))
            total_gain_dbi = float(row_match.group(5))
            theta_index = round(theta_deg / self.PATTERN_STEP_DEG)
            phi_index = round(phi_deg / self.PATTERN_STEP_DEG) % phi_count
            if theta_index < theta_count:
                current_grid[theta_index][phi_index] = total_gain_dbi

        if len(grids) != len(freqs_mhz):
            raise RuntimeError(
                f"expected {len(freqs_mhz)} radiation pattern sections from "
                f"nec2c, parsed {len(grids)}")
        patterns = []
        for freq_mhz, grid in zip(freqs_mhz, grids):
            if any(gain is None for row in grid for gain in row):
                raise RuntimeError(
                    f"incomplete radiation pattern grid at {freq_mhz} MHz")
            patterns.append(RadiationPattern(
                freq_mhz=freq_mhz,
                theta_step_deg=self.PATTERN_STEP_DEG,
                phi_step_deg=self.PATTERN_STEP_DEG,
                gains_dbi=tuple(tuple(row) for row in grid),
            ))
        return patterns


@dataclasses.dataclass(frozen=True)
class RadiationPattern:
    """Total-power gain (dBi) over the upper hemisphere at one frequency.

    ``gains_dbi`` is indexed ``[theta_index][phi_index]``; theta is measured
    from zenith (0 = straight up, 90 = horizon) and phi from the wire axis.
    """

    freq_mhz: float
    theta_step_deg: float
    phi_step_deg: float
    gains_dbi: tuple[tuple[float, ...], ...]

    def max_position(self) -> tuple[int, int]:
        """(theta_index, phi_index) of the maximum total gain."""
        best_indices = (0, 0)
        best_gain = -1e9
        for theta_index, gain_row in enumerate(self.gains_dbi):
            for phi_index, gain in enumerate(gain_row):
                if gain > best_gain:
                    best_gain = gain
                    best_indices = (theta_index, phi_index)
        return best_indices


@dataclasses.dataclass(frozen=True)
class PatternCuts:
    """Display-ready azimuth and elevation cuts through the pattern maximum."""

    max_gain_dbi: float
    takeoff_elevation_deg: float
    azimuth_cut_elevation_deg: float
    elevation_cut_azimuth_deg: float
    azimuth_deg: tuple[float, ...]
    azimuth_gain_dbi: tuple[float, ...]
    elevation_deg: tuple[float, ...]
    elevation_gain_dbi: tuple[float, ...]


def pattern_cuts(pattern: RadiationPattern) -> PatternCuts:
    """Choose informative azimuth and elevation cuts for display.

    Both cuts pass through the pattern maximum. When the maximum is at
    zenith (NVIS behavior on low bands), the azimuth there is degenerate,
    so the azimuth cut drops to 45 degrees elevation and the elevation cut
    uses the plane broadside to the wire.
    """
    theta_max_index, phi_max_index = pattern.max_position()
    theta_max_deg = theta_max_index * pattern.theta_step_deg
    max_gain = pattern.gains_dbi[theta_max_index][phi_max_index]
    phi_count = len(pattern.gains_dbi[0])

    if theta_max_index == 0:
        azimuth_theta_index = round(45.0 / pattern.theta_step_deg)
        elevation_phi_index = round(90.0 / pattern.phi_step_deg)
    else:
        azimuth_theta_index = theta_max_index
        elevation_phi_index = phi_max_index

    azimuth_deg = tuple(phi_index * pattern.phi_step_deg
                        for phi_index in range(phi_count))
    azimuth_gain = tuple(pattern.gains_dbi[azimuth_theta_index])

    # Elevation runs 0-180 degrees across the sky: horizon at the cut
    # azimuth, up through zenith, down to the horizon on the opposite side.
    opposite_phi_index = (elevation_phi_index + phi_count // 2) % phi_count
    elevation_deg = []
    elevation_gain = []
    elevation_step = pattern.theta_step_deg
    step_count = round(180.0 / elevation_step)
    for step_index in range(step_count + 1):
        elevation = step_index * elevation_step
        if elevation <= 90.0:
            theta_index = round((90.0 - elevation) / pattern.theta_step_deg)
            phi_index = elevation_phi_index
        else:
            theta_index = round((elevation - 90.0) / pattern.theta_step_deg)
            phi_index = opposite_phi_index
        elevation_deg.append(elevation)
        elevation_gain.append(pattern.gains_dbi[theta_index][phi_index])

    return PatternCuts(
        max_gain_dbi=max_gain,
        takeoff_elevation_deg=90.0 - theta_max_deg,
        azimuth_cut_elevation_deg=90.0 - azimuth_theta_index * pattern.theta_step_deg,
        elevation_cut_azimuth_deg=elevation_phi_index * pattern.phi_step_deg,
        azimuth_deg=azimuth_deg,
        azimuth_gain_dbi=azimuth_gain,
        elevation_deg=tuple(elevation_deg),
        elevation_gain_dbi=tuple(elevation_gain),
    )


class PatternCache:
    """Memoizes NEC2 radiation patterns by antenna length, height, and ground."""

    def __init__(self, wire_radius_m: float, nec2c_path: str) -> None:
        self.wire_radius_m = wire_radius_m
        self.nec2c_path = nec2c_path
        self._results: dict[tuple[int, int, GroundParameters],
                            list[RadiationPattern]] = {}

    def patterns(self, antenna_length_ft: float, height_ft: float,
                 ground: GroundParameters) -> list[RadiationPattern]:
        key = (round(antenna_length_ft * 10), round(height_ft * 10), ground)
        if key not in self._results:
            nec_model = Nec2DoubletModel(
                antenna_length_ft=float(key[0]) / 10.0,
                ground=ground,
                wire_radius_m=self.wire_radius_m,
                nec2c_path=self.nec2c_path,
            )
            center_freqs = [band.center_mhz for band in BANDS]
            self._results[key] = nec_model.radiation_patterns(
                float(key[1]) / 10.0, center_freqs)
        return self._results[key]


class FeedpointCache:
    """Memoizes NEC2 feedpoint impedances by antenna length, height, and ground.

    Lengths and heights are rounded to 0.1 ft (finer than both the imperial
    1 ft and metric 0.1 m UI resolutions), so revisiting a setting hits the
    cache instead of re-running nec2c.
    """

    def __init__(self, wire_radius_m: float, nec2c_path: str) -> None:
        self.wire_radius_m = wire_radius_m
        self.nec2c_path = nec2c_path
        self._results: dict[tuple[int, int, GroundParameters], list[complex]] = {}

    def impedances(self, antenna_length_ft: float, height_ft: float,
                   ground: GroundParameters) -> list[complex]:
        key = (round(antenna_length_ft * 10), round(height_ft * 10), ground)
        if key not in self._results:
            nec_model = Nec2DoubletModel(
                antenna_length_ft=float(key[0]) / 10.0,
                ground=ground,
                wire_radius_m=self.wire_radius_m,
                nec2c_path=self.nec2c_path,
            )
            self._results[key] = nec_model.feedpoint_impedances(
                float(key[1]) / 10.0, band_sample_freqs())
        return self._results[key]

    def is_cached(self, antenna_length_ft: float, height_ft: float,
                  ground: GroundParameters) -> bool:
        key = (round(antenna_length_ft * 10), round(height_ft * 10), ground)
        return key in self._results


# ─── Transmission line and matching network ──────────────────────────────────

class LadderLine:
    """Open-wire feed line: matched loss model and impedance transformation.

    Matched loss scales with sqrt(f) from published ladder-line figures; the
    transformation uses the lossy-line result Zin = Z0 (ZL + Z0 tanh γl) /
    (Z0 + ZL tanh γl) with the phase length corrected for the line's velocity
    factor, so ``length_ft`` is the physical (tape-measure) length; and the
    total dissipation under mismatch uses the exact lossy-line loss formula.
    """

    def __init__(self, characteristic_z_ohms: float, length_ft: float) -> None:
        self.characteristic_z_ohms = characteristic_z_ohms
        self.length_ft = length_ft

    # dB/100ft at 1 MHz: 300 ohm window line, 450 ohm window line, and
    # 600 ohm open-wire line (widest spacing, lowest loss)
    LOSS_DB_COEFFICIENTS = {300.0: 0.16, 450.0: 0.10, 600.0: 0.07}
    # velocity factors: solid-dielectric twinlead, windowed line, and
    # nearly-bare open-wire line
    VELOCITY_FACTORS = {300.0: 0.80, 450.0: 0.91, 600.0: 0.97}

    def velocity_factor(self) -> float:
        return self.VELOCITY_FACTORS.get(self.characteristic_z_ohms, 0.91)

    def matched_loss_db_per_100ft(self, freq_mhz: float) -> float:
        loss_coefficient = self.LOSS_DB_COEFFICIENTS.get(
            self.characteristic_z_ohms, 0.10)
        return loss_coefficient * math.sqrt(freq_mhz)

    def transform_to_input(self, z_load: complex, freq_mhz: float) -> complex:
        """Impedance seen at the shack end of the line for a given feedpoint load."""
        wavelength_in_line_m = (SPEED_OF_LIGHT_M_S * self.velocity_factor()
                                / (freq_mhz * 1e6))
        length_m = self.length_ft * FEET_TO_METERS
        phase_length_rad = 2.0 * math.pi * length_m / wavelength_in_line_m
        matched_loss_db = self.matched_loss_db_per_100ft(freq_mhz) * self.length_ft / 100.0
        attenuation_nepers = matched_loss_db * math.log(10) / 20.0

        propagation_length = complex(attenuation_nepers, phase_length_rad)
        tanh_gamma = cmath.tanh(propagation_length)
        z_characteristic = complex(self.characteristic_z_ohms, 0.0)

        denominator = z_characteristic + z_load * tanh_gamma
        if abs(denominator) < 1e-6:
            return complex(10000.0, 0.0)
        return z_characteristic * (z_load + z_characteristic * tanh_gamma) / denominator

    def total_loss_db(self, z_feedpoint: complex, freq_mhz: float) -> float:
        """Exact total loss of the mismatched line.

        Standard lossy-line result: total = 10 log10[(a² − |Γ|²) / (a (1 − |Γ|²))]
        with a the one-way matched loss power ratio and Γ the reflection
        coefficient at the load. Reduces to the matched loss when Γ = 0.
        """
        matched_total_db = self.matched_loss_db_per_100ft(freq_mhz) * self.length_ft / 100.0
        z_characteristic = complex(self.characteristic_z_ohms, 0.0)
        reflection = ((z_feedpoint - z_characteristic)
                      / (z_feedpoint + z_characteristic))
        # |Γ|² → 1 only for pathological loads; the clamp keeps the log finite
        reflection_power = min(abs(reflection) ** 2, 0.9999)
        matched_ratio = 10.0 ** (matched_total_db / 10.0)
        total_ratio = ((matched_ratio ** 2 - reflection_power)
                       / (matched_ratio * (1.0 - reflection_power)))
        return 10.0 * math.log10(total_ratio)


def swr_from_impedance(z_input: complex, z_reference: float) -> float:
    """SWR of z_input relative to a real reference impedance, clamped at 999."""
    reflection_magnitude = abs(z_input - z_reference) / abs(z_input + z_reference)
    if reflection_magnitude >= 1.0:
        return SWR_CLAMP
    return (1.0 + reflection_magnitude) / (1.0 - reflection_magnitude)


def tuner_loss_db(z_after_balun: complex, unloaded_q: float = 100.0) -> float:
    """Estimated T-network tuner loss matching z_after_balun to 50 ohms.

    Uses the loaded-Q model from the original app: an L-network minimum Q for
    the resistance transformation, RSS-combined with the Q burden of the
    reactance cancellation, and a 1.5x section factor for a T-network.
    """
    resistance = max(z_after_balun.real, 0.1)
    reactance = z_after_balun.imag

    higher_r = max(resistance, TUNER_REFERENCE_OHMS)
    lower_r = min(resistance, TUNER_REFERENCE_OHMS)
    transform_q = math.sqrt(higher_r / lower_r - 1.0)
    reactance_q = abs(reactance) / lower_r
    effective_q = math.hypot(transform_q, reactance_q)

    loss_factor = (1.0 + effective_q / unloaded_q) ** 1.5
    loss_db = 10.0 * math.log10(loss_factor)
    return min(loss_db, 20.0)


# ─── System analysis ─────────────────────────────────────────────────────────

@dataclasses.dataclass(frozen=True)
class BandResult:
    """Signal-chain analysis of one band at its judged frequencies.

    ``swr`` (and pass/fail) is the worst judged frequency, and
    ``judged_swrs`` holds the SWR at each judged frequency in ascending
    frequency order; the losses and ``efficiency_pct`` come from the least
    efficient judged frequency; ``feedpoint_z``/``tuner_z`` are taken where
    SWR is highest, so they agree with ``swr``.
    """

    band: Band
    judge_at: JudgeAt
    feedpoint_z: complex
    tuner_z: complex
    swr: float
    judged_swrs: tuple[float, ...]
    line_loss_db: float
    tuner_loss_db: float
    total_loss_db: float
    efficiency_pct: float
    min_tuner_resistance: float
    balun_stress: bool
    judged_samples: tuple[tuple[float, complex], ...]
    swr_limit: float = SWR_LIMIT

    @property
    def passes_swr(self) -> bool:
        return self.swr <= self.swr_limit

    @property
    def passes_resistance(self) -> bool:
        return self.min_tuner_resistance >= MIN_TUNER_RESISTANCE_OHMS

    @property
    def passes(self) -> bool:
        return self.passes_swr and self.passes_resistance


class DoubletSystemAnalyzer:
    """Chains the NEC2 feedpoint model through the feed line, balun, and tuner."""

    def __init__(self, nec_model: Nec2DoubletModel, feed_line: LadderLine,
                 balun_ratio: int, max_swr: float = SWR_LIMIT,
                 judge_at: JudgeAt = DEFAULT_JUDGE_AT) -> None:
        self.nec_model = nec_model
        self.feed_line = feed_line
        self.balun_ratio = balun_ratio
        self.max_swr = max_swr
        self.judge_at = judge_at

    def analyze(self, height_ft: float) -> list[BandResult]:
        feedpoint_impedances = self.nec_model.feedpoint_impedances(
            height_ft, band_sample_freqs())
        return [analyze_band(band, band_samples, self.feed_line,
                             self.balun_ratio, self.max_swr, self.judge_at)
                for band, band_samples
                in zip(BANDS, group_impedances_by_band(feedpoint_impedances))]


@dataclasses.dataclass(frozen=True)
class _FrequencySample:
    """Signal chain evaluated at one in-band frequency."""

    z_feedpoint: complex
    z_balun_input: complex
    z_after_balun: complex
    swr: float
    line_loss_db: float
    tuner_loss_db: float
    total_loss_db: float
    efficiency_pct: float


def analyze_band(band: Band,
                 feedpoint_samples: tuple[tuple[float, complex], ...],
                 feed_line: LadderLine, balun_ratio: int,
                 max_swr: float = SWR_LIMIT,
                 judge_at: JudgeAt = DEFAULT_JUDGE_AT) -> BandResult:
    """Feedpoint -> line -> balun -> tuner chain at the band's judged frequencies.

    ``feedpoint_samples`` holds (frequency MHz, feedpoint Z) pairs for every
    frequency in ``Band.sample_freqs``; only the ones ``judge_at`` selects
    are analyzed.
    """
    judged_freqs = band.judged_freqs(judge_at)
    judged_samples = tuple((freq, z_feedpoint)
                           for freq, z_feedpoint in feedpoint_samples
                           if freq in judged_freqs)
    samples = [_analyze_frequency(freq, z_feedpoint, feed_line, balun_ratio)
               for freq, z_feedpoint in judged_samples]
    highest_swr = max(samples, key=lambda sample: sample.swr)
    least_efficient = min(samples, key=lambda sample: sample.efficiency_pct)
    balun_stress = any(
        abs(sample.z_balun_input) > BALUN_STRESS_MAX_Z_OHMS
        or sample.z_balun_input.real < BALUN_STRESS_MIN_R_OHMS
        for sample in samples)
    return BandResult(
        band=band,
        judge_at=judge_at,
        feedpoint_z=highest_swr.z_feedpoint,
        tuner_z=highest_swr.z_after_balun,
        swr=highest_swr.swr,
        judged_swrs=tuple(sample.swr for sample in samples),
        line_loss_db=least_efficient.line_loss_db,
        tuner_loss_db=least_efficient.tuner_loss_db,
        total_loss_db=least_efficient.total_loss_db,
        efficiency_pct=least_efficient.efficiency_pct,
        min_tuner_resistance=min(sample.z_after_balun.real
                                 for sample in samples),
        balun_stress=balun_stress,
        judged_samples=judged_samples,
        swr_limit=max_swr,
    )


def _analyze_frequency(freq_mhz: float, z_feedpoint: complex,
                       feed_line: LadderLine,
                       balun_ratio: int) -> _FrequencySample:
    z_balun_input = feed_line.transform_to_input(z_feedpoint, freq_mhz)
    z_after_balun = z_balun_input / balun_ratio
    swr = swr_from_impedance(z_after_balun, TUNER_REFERENCE_OHMS)
    line_loss = feed_line.total_loss_db(z_feedpoint, freq_mhz)
    tuner_loss = tuner_loss_db(z_after_balun)
    total_loss = line_loss + tuner_loss
    efficiency = 100.0 * 10.0 ** (-total_loss / 10.0)
    return _FrequencySample(
        z_feedpoint=z_feedpoint,
        z_balun_input=z_balun_input,
        z_after_balun=z_after_balun,
        swr=min(swr, SWR_CLAMP),
        line_loss_db=line_loss,
        tuner_loss_db=tuner_loss,
        total_loss_db=total_loss,
        efficiency_pct=efficiency,
    )


# ─── Text reports ────────────────────────────────────────────────────────────

def print_configuration(args: argparse.Namespace, ground: GroundParameters) -> None:
    print("Doublet Antenna Analyzer (NEC2)")
    print("=" * 78)
    print(f"Antenna:    {args.antenna_length:.0f} ft doublet, "
          f"#{args.wire_radius_mm:.1f} mm radius wire, {args.height:.0f} ft high")
    print(f"Feed line:  {args.feed_length:.0f} ft of {args.z0:.0f} Ω ladder line")
    print(f"Matching:   {args.balun}:1 balun into 50 Ω tuner "
          f"(T-network, Qu=100)")
    print(f"Ground:     Sommerfeld-Norton, εr={ground.relative_permittivity:.1f}, "
          f"σ={ground.conductivity_s_per_m:.3f} S/m")
    print(f"Target:     SWR ≤ {args.max_swr:g} and "
          f"R ≥ {MIN_TUNER_RESISTANCE_OHMS:.0f} Ω per band, "
          f"judged {args.judge_at.phrase}")


def print_band_table(results: list[BandResult]) -> None:
    print()
    header = (f"{'Band':<5} {'Judged MHz':>13} {'Feedpoint Z (ohm)':>22} "
              f"{'Tuner Z (ohm)':>20} {'SWR':>11} {'Line':>6} "
              f"{'Tuner':>6} {'Total':>6} {'Eff':>5}")
    print(header)
    print("-" * len(header))
    for result in results:
        flag = "ok" if result.passes else ("lowR" if result.passes_swr else "SWR!")
        if result.balun_stress:
            flag += " B!"
        print(f"{result.band.name:<5} {_format_judged_freqs(result):>13} "
              f"{_format_z(result.feedpoint_z):>22} "
              f"{_format_z(result.tuner_z):>20} "
              f"{_format_judged_swrs(result):>11} "
              f"{result.line_loss_db:>5.2f} {result.tuner_loss_db:>6.2f} "
              f"{result.total_loss_db:>6.2f} {result.efficiency_pct:>4.0f}%  {flag}")
    print("-" * len(header))
    swr_limit = results[0].swr_limit
    print(f"Judged {results[0].judge_at.phrase}: pass/fail uses the worst judged "
          "frequency, loss and efficiency the least efficient one, and Z is "
          "shown where SWR is highest.")
    print("Line/Tuner/Total columns are loss in dB; "
          f"pass = SWR <= {swr_limit:g} and R >= {MIN_TUNER_RESISTANCE_OHMS:.0f} ohm; "
          f"B! = balun stress (|Z| > {BALUN_STRESS_MAX_Z_OHMS:.0f} or "
          f"R < {BALUN_STRESS_MIN_R_OHMS:.0f} ohm at the balun)")


def _format_judged_freqs(result: BandResult) -> str:
    """Judged frequencies, or the allocation edges when judging the whole band."""
    if result.judge_at is JudgeAt.BAND:
        return f"{result.band.low_mhz:.3f}-{result.band.high_mhz:.3f}"
    return "/".join(f"{freq:.3f}"
                    for freq in result.band.judged_freqs(result.judge_at))


def _format_z(z_value: complex) -> str:
    sign = "+" if z_value.imag >= 0 else "-"
    return f"{z_value.real:.1f} {sign} j{abs(z_value.imag):.1f}"


def _format_judged_swrs(result: BandResult) -> str:
    """SWR at each judged frequency; the min-max range for the whole band."""
    if result.judge_at is JudgeAt.BAND:
        return f"{_format_swr(min(result.judged_swrs))}-{_format_swr(result.swr)}"
    return "/".join(_format_swr(swr) for swr in result.judged_swrs)


def _format_swr(swr: float) -> str:
    return ">100" if swr > 100 else f"{swr:.1f}"


def print_summary(results: list[BandResult]) -> None:
    max_swr = max(result.swr for result in results)
    min_resistance = min(result.min_tuner_resistance for result in results)
    worst_efficiency = min(result.efficiency_pct for result in results)
    failing_bands = [result.band.name for result in results if not result.passes]
    stressed_bands = [result.band.name for result in results
                      if result.balun_stress]
    judge_phrase = results[0].judge_at.phrase
    print()
    if not failing_bands:
        print(f"ALL BANDS PASS {judge_phrase} (SWR <= {results[0].swr_limit:g} "
              f"and R >= {MIN_TUNER_RESISTANCE_OHMS:.0f} ohm)")
    else:
        print(f"FAILING BANDS {judge_phrase}: {', '.join(failing_bands)}")
    max_swr_text = ">100" if max_swr > 100 else f"{max_swr:.1f}"
    print(f"Max SWR: {max_swr_text}:1 | Min R: {min_resistance:.1f} ohm | "
          f"Worst efficiency: {worst_efficiency:.0f}%")
    if stressed_bands:
        print(f"Balun stress likely on: {', '.join(stressed_bands)} "
              "(extreme impedance at the balun; expect heating)")


def print_pattern_table(patterns: list[RadiationPattern]) -> None:
    print("\nRadiation pattern summary")
    for band, pattern in zip(BANDS, patterns):
        cuts = pattern_cuts(pattern)
        nvis_note = "  (NVIS: maximum at zenith)" \
            if cuts.takeoff_elevation_deg >= 85 else ""
        print(f"{band.name:<5} max gain {cuts.max_gain_dbi:5.1f} dBi at "
              f"{cuts.takeoff_elevation_deg:3.0f} deg elevation, azimuth "
              f"{cuts.elevation_cut_azimuth_deg:3.0f} deg from wire{nvis_note}")


def print_height_sweep_table(heights_ft: list[float],
                             sweep_results: list[list[BandResult]]) -> None:
    judge_phrase = sweep_results[0][0].judge_at.phrase
    print(f"\nSWR at tuner vs antenna height (ft), judged {judge_phrase}")
    band_headers = "".join(f"{band.name:>8}" for band in BANDS)
    print(f"{'Height':>6}{band_headers}")
    for height, results in zip(heights_ft, sweep_results):
        swr_cells = "".join(
            f"{'>100':>8}" if result.swr > 100 else f"{result.swr:>8.1f}"
            for result in results)
        all_pass_mark = "  <- all pass" if all(r.passes for r in results) else ""
        print(f"{height:>6.0f}{swr_cells}{all_pass_mark}")


# ─── Plots ───────────────────────────────────────────────────────────────────

def use_plain_swr_ticks(axes: plt.Axes) -> None:
    """Label a log-scale SWR axis with plain numbers instead of powers of ten."""
    swr_axis_ticks = (1, 2, 3, 5, 10, 20, 50, 100)
    axes.set_yticks(swr_axis_ticks)
    axes.yaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:g}"))
    axes.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def swr_color(swr: float, swr_limit: float = SWR_LIMIT) -> str:
    """Graded color below the acceptance limit, red beyond it."""
    if swr > swr_limit:
        return "#ef4444"
    if swr <= 3:
        return "#22c55e"
    if swr <= 5:
        return "#84cc16"
    if swr <= 8:
        return "#eab308"
    return "#f97316"


def efficiency_color(efficiency_pct: float) -> str:
    if efficiency_pct >= 80:
        return "#22c55e"
    if efficiency_pct >= 60:
        return "#84cc16"
    if efficiency_pct >= 40:
        return "#eab308"
    if efficiency_pct >= 25:
        return "#f97316"
    return "#ef4444"


class AnalysisPlotter:
    """Writes the SWR, efficiency, heatmap, and height-sweep PNGs."""

    def __init__(self, output_dir: Path, config_label: str) -> None:
        self.output_dir = output_dir
        self.config_label = config_label
        self.output_dir.mkdir(parents=True, exist_ok=True)
        plt.style.use("dark_background")

    def plot_swr_bars(self, results: list[BandResult], balun_ratio: int) -> None:
        swr_limit = results[0].swr_limit
        bar_ceiling = max(15.0, swr_limit * 1.25)
        band_names = [result.band.name for result in results]
        clamped_swrs = [min(result.swr, bar_ceiling) for result in results]
        bar_colors = [swr_color(result.swr, swr_limit) for result in results]

        figure, axes = plt.subplots(figsize=(9, 5))
        axes.bar(band_names, clamped_swrs, color=bar_colors, alpha=0.9)
        axes.axhline(swr_limit, color="#ef4444", linestyle="--", linewidth=1.2,
                     label=f"SWR {swr_limit:g} limit")
        for bar_index, result in enumerate(results):
            label = ">100" if result.swr > 100 else f"{result.swr:.1f}"
            axes.text(bar_index, min(result.swr, bar_ceiling) + 0.25, label,
                      ha="center", fontsize=10, fontweight="bold",
                      color=swr_color(result.swr, swr_limit))
        axes.set_ylim(0, bar_ceiling * 1.1)
        axes.set_ylabel("SWR at tuner (vs 50 Ω)")
        axes.set_title(f"SWR by band after {balun_ratio}:1 balun\n{self.config_label}")
        axes.legend(loc="upper right")
        self._save(figure, "swr_by_band.png")

    def plot_efficiency_bars(self, results: list[BandResult]) -> None:
        band_names = [result.band.name for result in results]
        efficiencies = [result.efficiency_pct for result in results]
        bar_colors = [efficiency_color(value) for value in efficiencies]

        figure, axes = plt.subplots(figsize=(9, 5))
        axes.bar(band_names, [100] * len(results), color="white", alpha=0.05)
        axes.bar(band_names, efficiencies, color=bar_colors, alpha=0.9)
        axes.axhline(50, color="#f97316", linestyle="--", linewidth=1.2,
                     label="50% threshold")
        for bar_index, result in enumerate(results):
            axes.text(bar_index, result.efficiency_pct + 2,
                      f"{result.efficiency_pct:.0f}%", ha="center", fontsize=10,
                      fontweight="bold", color=efficiency_color(result.efficiency_pct))
            axes.text(bar_index, max(result.efficiency_pct / 2, 4),
                      f"{result.total_loss_db:.1f} dB", ha="center", fontsize=8,
                      color="black" if result.efficiency_pct > 15 else "white")
        axes.set_ylim(0, 112)
        axes.set_ylabel("Power delivered to antenna (%)")
        axes.set_title(f"Estimated efficiency (line + tuner loss)\n{self.config_label}")
        axes.legend(loc="upper right")
        self._save(figure, "efficiency_by_band.png")

    def plot_swr_heatmap(self, results: list[BandResult], feed_line: LadderLine,
                         balun_ratio: int, selected_feed_length_ft: float) -> None:
        """SWR vs feed line length, reusing the NEC2 feedpoint impedances."""
        feed_lengths = list(range(10, 151, 2))
        swr_grid = []
        for feed_length in feed_lengths:
            trial_line = LadderLine(feed_line.characteristic_z_ohms, float(feed_length))
            row = []
            for result in results:
                swr = max(
                    swr_from_impedance(
                        trial_line.transform_to_input(z_feedpoint, freq)
                        / balun_ratio, TUNER_REFERENCE_OHMS)
                    for freq, z_feedpoint in result.judged_samples)
                row.append(min(swr, 15.0))
            swr_grid.append(row)

        figure, axes = plt.subplots(figsize=(8, 10))
        color_norm = matplotlib.colors.Normalize(vmin=1.0, vmax=15.0)
        mesh = axes.pcolormesh(range(len(BANDS)), feed_lengths, swr_grid,
                               cmap="RdYlGn_r", norm=color_norm, shading="nearest")
        axes.set_xticks(range(len(BANDS)))
        axes.set_xticklabels([band.name for band in BANDS])
        axes.axhline(selected_feed_length_ft, color="#38bdf8", linewidth=1.5,
                     linestyle="--", label=f"selected: {selected_feed_length_ft:.0f} ft")
        axes.set_ylabel("Feed line length (ft)")
        axes.set_title(f"SWR at tuner vs feed line length\n{self.config_label}")
        axes.legend(loc="upper right")
        figure.colorbar(mesh, ax=axes, label="SWR (clamped at 15)")
        self._save(figure, "swr_heatmap.png")

    def plot_patterns(self, patterns: list[RadiationPattern]) -> None:
        """Azimuth and elevation gain cuts, one polar chart each, all bands."""
        figure = plt.figure(figsize=(13, 6.5))
        azimuth_axes = figure.add_subplot(1, 2, 1, projection="polar")
        elevation_axes = figure.add_subplot(1, 2, 2, projection="polar")

        gain_floor_dbi = -30.0
        top_gain = max(pattern_cuts(p).max_gain_dbi for p in patterns)
        for band, pattern in zip(BANDS, patterns):
            cuts = pattern_cuts(pattern)
            azimuth_rad = [math.radians(az) for az in
                           (*cuts.azimuth_deg, cuts.azimuth_deg[0])]
            azimuth_gain = [max(g, gain_floor_dbi) for g in
                            (*cuts.azimuth_gain_dbi, cuts.azimuth_gain_dbi[0])]
            azimuth_axes.plot(azimuth_rad, azimuth_gain, linewidth=1.4,
                              label=band.name)
            elevation_rad = [math.radians(el) for el in cuts.elevation_deg]
            elevation_gain = [max(g, gain_floor_dbi)
                              for g in cuts.elevation_gain_dbi]
            elevation_axes.plot(elevation_rad, elevation_gain, linewidth=1.4)

        azimuth_axes.set_theta_zero_location("N")
        azimuth_axes.set_ylim(gain_floor_dbi, math.ceil(top_gain) + 2)
        azimuth_axes.set_title("Azimuth cut at each band's takeoff elevation\n"
                               "(0° = wire axis, gain in dBi)", fontsize=10)
        elevation_axes.set_thetamin(0)
        elevation_axes.set_thetamax(180)
        elevation_axes.set_ylim(gain_floor_dbi, math.ceil(top_gain) + 2)
        elevation_axes.set_title("Elevation cut through pattern maximum\n"
                                 "(0° = horizon, 90° = zenith, gain in dBi)",
                                 fontsize=10)
        figure.legend(loc="lower center", ncols=5, fontsize=9)
        figure.suptitle(self.config_label, fontsize=11)
        self._save(figure, "radiation_patterns.png")

    def plot_height_sweep(self, heights_ft: list[float],
                          sweep_results: list[list[BandResult]],
                          selected_height_ft: float) -> None:
        figure, axes = plt.subplots(figsize=(9, 6))
        for band_index, band in enumerate(BANDS):
            band_swrs = [min(results[band_index].swr, 100.0)
                         for results in sweep_results]
            axes.plot(heights_ft, band_swrs, marker="o", markersize=3,
                      linewidth=1.5, label=band.name)
        axes.axhline(sweep_results[0][0].swr_limit, color="#ef4444",
                     linestyle="--", linewidth=1.2)
        axes.axvline(selected_height_ft, color="#38bdf8", linestyle=":",
                     linewidth=1.2, label=f"selected: {selected_height_ft:.0f} ft")
        axes.set_yscale("log")
        use_plain_swr_ticks(axes)
        axes.set_xlabel("Antenna height (ft)")
        axes.set_ylabel("SWR at tuner (log scale, clamped at 100)")
        axes.set_title(f"SWR vs antenna height\n{self.config_label}")
        axes.legend(ncols=4, fontsize=9)
        axes.grid(True, which="both", alpha=0.25)
        self._save(figure, "swr_vs_height.png")

    def _save(self, figure: plt.Figure, filename: str) -> None:
        output_path = self.output_dir / filename
        figure.tight_layout()
        figure.savefig(output_path, dpi=130)
        plt.close(figure)
        print(f"  wrote {output_path}")


# ─── Configuration optimizer ─────────────────────────────────────────────────

@dataclasses.dataclass(frozen=True)
class ConfigurationResult:
    """One antenna/feed line combination whose required bands all pass.

    ``max_swr`` and ``worst_efficiency_pct`` are computed over the required
    bands only; ``band_results`` covers every analyzed band for display.
    """

    antenna_length_ft: float
    feed_length_ft: float
    feed_z0: float
    max_swr: float
    worst_efficiency_pct: float
    band_results: tuple[BandResult, ...]


class ConfigurationOptimizer:
    """Sweeps antenna length, feed length, and line Z0 for passing configs.

    Feedpoint impedances come from the supplied callable (one call per
    antenna length, typically NEC2-backed and possibly cached); the feed
    line and balun sweeps reuse those impedances. Only the required bands
    gate acceptance and ranking; the others are still analyzed and included
    in each result for display.
    """

    # 10 ft ≈ a 6m half-wave; 260 ft reaches just past 160m resonance (~246 ft)
    ANTENNA_LENGTHS_FT = tuple(range(10, 261, 2))
    # 150 ft covers a full half-wave transformation period on 80m and up
    FEED_LENGTHS_FT = tuple(range(10, 151, 2))

    def __init__(self, feedpoint_supplier: Callable[[float], list[complex]],
                 balun_ratio: int,
                 feed_impedances: tuple[float, ...] = FEED_IMPEDANCES,
                 max_swr: float = SWR_LIMIT,
                 required_band_names: tuple[str, ...] | None = None,
                 max_antenna_ft: float | None = None,
                 min_feed_ft: float | None = None,
                 max_feed_ft: float | None = None,
                 judge_at: JudgeAt = DEFAULT_JUDGE_AT) -> None:
        self.feedpoint_supplier = feedpoint_supplier
        self.balun_ratio = balun_ratio
        self.feed_impedances = feed_impedances
        self.max_swr = max_swr
        self.judge_at = judge_at
        if required_band_names is None:
            required_band_names = tuple(band.name for band in BANDS)
        self.required_band_names = required_band_names
        self.antenna_lengths_ft = tuple(
            length for length in self.ANTENNA_LENGTHS_FT
            if max_antenna_ft is None or length <= max_antenna_ft)
        self.feed_lengths_ft = tuple(
            length for length in self.FEED_LENGTHS_FT
            if (min_feed_ft is None or length >= min_feed_ft)
            and (max_feed_ft is None or length <= max_feed_ft))
        if not self.antenna_lengths_ft:
            raise ValueError(
                f"no antenna lengths within the site limit in the "
                f"{self.ANTENNA_LENGTHS_FT[0]}-{self.ANTENNA_LENGTHS_FT[-1]} ft "
                "search grid")
        if not self.feed_lengths_ft:
            raise ValueError(
                "no feed line lengths within the site limits in the "
                "2 ft search grid")

    def find_best_configs(self, top_count: int = 20) -> list[ConfigurationResult]:
        passing_configs: list[ConfigurationResult] = []
        for antenna_length in self.antenna_lengths_ft:
            feedpoint_impedances = self.feedpoint_supplier(float(antenna_length))
            for feed_z0 in self.feed_impedances:
                for feed_length in self.feed_lengths_ft:
                    config = self._evaluate(float(antenna_length), float(feed_length),
                                            feed_z0, feedpoint_impedances)
                    if config is not None:
                        passing_configs.append(config)
        passing_configs.sort(key=lambda config: config.worst_efficiency_pct,
                             reverse=True)
        return passing_configs[:top_count]

    def _evaluate(self, antenna_length_ft: float, feed_length_ft: float,
                  feed_z0: float,
                  feedpoint_impedances: list[complex]) -> ConfigurationResult | None:
        feed_line = LadderLine(feed_z0, feed_length_ft)
        band_results = [analyze_band(band, band_samples, feed_line,
                                     self.balun_ratio, self.max_swr,
                                     self.judge_at)
                        for band, band_samples
                        in zip(BANDS, group_impedances_by_band(feedpoint_impedances))]
        required_results = [result for result in band_results
                            if result.band.name in self.required_band_names]
        if not all(result.passes for result in required_results):
            return None
        return ConfigurationResult(
            antenna_length_ft=antenna_length_ft,
            feed_length_ft=feed_length_ft,
            feed_z0=feed_z0,
            max_swr=max(result.swr for result in required_results),
            worst_efficiency_pct=min(result.efficiency_pct
                                     for result in required_results),
            band_results=tuple(band_results),
        )


def print_best_configs(configs: list[ConfigurationResult],
                       judge_at: JudgeAt) -> None:
    print(f"\nTop configurations (required bands pass {judge_at.phrase}, "
          "ranked by worst-band efficiency)")
    if not configs:
        print("  none found — no combination passes on all bands")
        return
    header = (f"{'#':>3} {'Ant ft':>7} {'Feed ft':>8} {'Z0':>5} {'MaxSWR':>7} "
              f"{'WorstEff':>9}  Band SWRs")
    print(header)
    print("-" * 96)
    for rank, config in enumerate(configs, start=1):
        band_swrs = " ".join(
            f"{result.band.name}:{result.swr:.1f}" for result in config.band_results)
        print(f"{rank:>3} {config.antenna_length_ft:>7.0f} "
              f"{config.feed_length_ft:>8.0f} {config.feed_z0:>5.0f} "
              f"{config.max_swr:>7.1f} {config.worst_efficiency_pct:>8.0f}%  "
              f"{band_swrs}")


if __name__ == "__main__":
    sys.exit(main())
