#!/usr/bin/env python3
"""Interactive matplotlib dashboard for the doublet antenna analyzer.

Recreates the interactivity of the original React app on top of the NEC2
analysis engine in ``doublet_analyzer``: sliders for antenna length, feed
line length, and antenna height; radio buttons for line impedance, balun
ratio, ground quality, and the frequencies each band is judged at; live
SWR / efficiency / heatmap / height-sweep
charts; and a one-click optimizer whose results can be loaded back into the
controls.

NEC2 feedpoint impedances are memoized per (antenna length, height, ground),
so revisiting a setting is instant; only new geometries pay for a nec2c run.
"""
from __future__ import annotations

import argparse
import sys

import matplotlib.cm
import matplotlib.colors
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, CheckButtons, RadioButtons, Slider

from doublet_analyzer import (
    BALUN_RATIOS,
    BANDS,
    DEFAULT_JUDGE_AT,
    FEED_IMPEDANCES,
    GROUND_PRESETS,
    MAX_HEIGHT_FT,
    MAX_SWR_LIMIT,
    MIN_HEIGHT_FT,
    MIN_SWR_LIMIT,
    MIN_TUNER_RESISTANCE_OHMS,
    SWR_LIMIT,
    TUNER_REFERENCE_OHMS,
    ZS6BKW_RATED_BANDS,
    BandResult,
    ConfigurationOptimizer,
    ConfigurationResult,
    FeedpointCache,
    GroundParameters,
    JudgeAt,
    LadderLine,
    analyze_band,
    efficiency_color,
    group_impedances_by_band,
    height_feet,
    resolve_nec2c,
    swr_color,
    swr_from_impedance,
    swr_limit_value,
    use_plain_swr_ticks,
)

ACCENT_ORANGE = "#f97316"
ACCENT_YELLOW = "#eab308"
ACCENT_GREEN = "#22c55e"
ACCENT_RED = "#ef4444"
ACCENT_BLUE = "#38bdf8"
LABEL_GRAY = "#8b949e"


def main() -> int:
    args = _parse_args()
    nec2c_path = resolve_nec2c(args.nec2c)
    if nec2c_path is None:
        print(f"error: nec2c executable not found ({args.nec2c!r}); "
              "install it with: sudo apt install nec2c", file=sys.stderr)
        return 1

    cache = FeedpointCache(wire_radius_m=args.wire_radius_mm / 1000.0,
                           nec2c_path=nec2c_path)
    dashboard = DoubletDashboard(
        cache=cache,
        antenna_length_ft=args.antenna_length,
        feed_length_ft=args.feed_length,
        feed_z0=args.z0,
        balun_ratio=args.balun,
        height_ft=args.height,
        ground_name=args.ground,
        max_swr=args.max_swr,
        judge_at=args.judge_at,
    )
    print("Building dashboard (the initial NEC2 height sweep takes about 25 s) ...")
    dashboard.build()
    dashboard.show()
    return 0


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Interactive NEC2 doublet analyzer dashboard.")
    # defaults are the ZS6BKW / G0GSF multiband doublet, a published design
    # this model reproduces
    parser.add_argument("--antenna-length", type=float, default=92.0,
                        help="initial doublet length in feet (default 92, ZS6BKW)")
    parser.add_argument("--feed-length", type=float, default=40.0,
                        help="initial ladder line length in feet (default 40, ZS6BKW)")
    parser.add_argument("--z0", type=float, default=450.0, choices=FEED_IMPEDANCES,
                        help="initial line impedance (default 450)")
    parser.add_argument("--balun", type=int, default=1, choices=BALUN_RATIOS,
                        help="initial balun ratio N:1 (default 1)")
    parser.add_argument("--height", type=height_feet, default=40.0,
                        help=f"initial antenna height in feet, {MIN_HEIGHT_FT:.0f}-"
                             f"{MAX_HEIGHT_FT:.0f} (default 40)")
    parser.add_argument("--ground", default="Average", choices=tuple(GROUND_PRESETS),
                        help="initial ground quality preset (default Average)")
    parser.add_argument("--max-swr", type=swr_limit_value, default=SWR_LIMIT,
                        help="initial maximum acceptable SWR, "
                             f"{MIN_SWR_LIMIT:g}-{MAX_SWR_LIMIT:g} "
                             f"(default {SWR_LIMIT:g})")
    parser.add_argument("--judge-at", type=JudgeAt, default=DEFAULT_JUDGE_AT,
                        metavar="{" + ",".join(mode.value for mode in JudgeAt) + "}",
                        help="initial frequencies that decide whether a band "
                             "passes: cw (CW/digital), phone, both (default), "
                             "or band (low edge, center, and high edge)")
    parser.add_argument("--wire-radius-mm", type=float, default=1.0,
                        help="antenna wire radius in mm (default 1.0)")
    parser.add_argument("--nec2c", default="nec2c",
                        help="path to the nec2c executable")
    return parser.parse_args()


class DoubletDashboard:
    """Matplotlib figure with controls, live charts, and the optimizer."""

    SWEEP_HEIGHTS_FT = tuple(range(int(MIN_HEIGHT_FT), int(MAX_HEIGHT_FT) + 1, 5))
    HEATMAP_FEED_LENGTHS_FT = tuple(range(10, 151, 2))
    HEATMAP_MAX_SWR = 15.0
    REFRESH_DEBOUNCE_MS = 250
    OPTIMIZER_TOP_COUNT = 8

    def __init__(self, cache: FeedpointCache, antenna_length_ft: float,
                 feed_length_ft: float, feed_z0: float, balun_ratio: int,
                 height_ft: float, ground_name: str,
                 max_swr: float = SWR_LIMIT,
                 judge_at: JudgeAt = DEFAULT_JUDGE_AT) -> None:
        self.cache = cache
        self.antenna_length_ft = antenna_length_ft
        self.feed_length_ft = feed_length_ft
        self.feed_z0 = feed_z0
        self.balun_ratio = balun_ratio
        self.height_ft = height_ft
        self.ground_name = ground_name
        self.max_swr = max_swr
        self.judge_at = judge_at
        # startup selection mirrors the web UI: the default (ZS6BKW)
        # antenna's rated bands must pass, the rest are informational
        self.selected_band_names = ZS6BKW_RATED_BANDS
        self._config_text_map: dict[object, ConfigurationResult] = {}

    # ── Figure construction ──────────────────────────────────────────────

    def build(self) -> None:
        plt.style.use("dark_background")
        self.figure = plt.figure(figsize=(15.5, 8.7))
        self.figure.canvas.manager.set_window_title("Doublet Antenna Analyzer (NEC2)")

        self._build_header()
        self._build_sliders()
        self._build_radios()
        self._build_band_checks()
        self._build_optimizer_panel()
        self._build_chart_axes()

        self._refresh_timer = self.figure.canvas.new_timer(
            interval=self.REFRESH_DEBOUNCE_MS)
        self._refresh_timer.single_shot = True
        self._refresh_timer.add_callback(self._refresh_now)
        self.figure.canvas.mpl_connect("pick_event", self._on_config_picked)

        self._refresh_now()

    def show(self) -> None:
        plt.show()

    def _build_header(self) -> None:
        self.figure.text(0.03, 0.955, "DOUBLET ANTENNA ANALYZER",
                         fontsize=14, fontweight="bold", color=ACCENT_ORANGE)
        self.figure.text(0.03, 0.925,
                         "NEC2 over real ground • ladder line • balun + tuner",
                         fontsize=9, color=LABEL_GRAY)
        self.status_text = self.figure.text(0.31, 0.955, "", fontsize=11,
                                            fontweight="bold")
        self.detail_text = self.figure.text(0.31, 0.928, "", fontsize=9,
                                            color=LABEL_GRAY)

    def _build_sliders(self) -> None:
        self.antenna_slider = self._make_slider(
            top_y=0.875, label="ANTENNA LENGTH (FT)", val_min=10, val_max=260,
            val_init=self.antenna_length_ft, color=ACCENT_ORANGE)
        self.feed_slider = self._make_slider(
            top_y=0.81, label="FEED LINE LENGTH (FT)", val_min=10, val_max=150,
            val_init=self.feed_length_ft, color=ACCENT_YELLOW)
        self.height_slider = self._make_slider(
            top_y=0.745, label="ANTENNA HEIGHT (FT)", val_min=MIN_HEIGHT_FT,
            val_max=MAX_HEIGHT_FT, val_init=self.height_ft, color=ACCENT_GREEN)
        self.max_swr_slider = self._make_slider(
            top_y=0.68, label="MAX ACCEPTABLE SWR", val_min=MIN_SWR_LIMIT,
            val_max=MAX_SWR_LIMIT, val_init=self.max_swr, color=ACCENT_RED,
            valstep=0.5)

    def _make_slider(self, top_y: float, label: str, val_min: float,
                     val_max: float, val_init: float, color: str,
                     valstep: float = 1.0) -> Slider:
        self.figure.text(0.045, top_y, label, fontsize=8, fontweight="bold",
                         color=LABEL_GRAY)
        slider_axes = self.figure.add_axes([0.045, top_y - 0.028, 0.16, 0.02])
        slider = Slider(slider_axes, "", val_min, val_max, valinit=val_init,
                        valstep=valstep, color=color)
        slider.valtext.set_fontweight("bold")
        slider.on_changed(self._on_control_changed)
        return slider

    def _build_radios(self) -> None:
        self.z0_radio = self._make_radio(
            position=[0.045, 0.528, 0.075, 0.08], label_y=0.615, label="LINE Z0",
            options=[f"{z0:.0f} Ω" for z0 in FEED_IMPEDANCES],
            active_index=FEED_IMPEDANCES.index(self.feed_z0))
        self.ground_radio = self._make_radio(
            position=[0.045, 0.393, 0.075, 0.085], label_y=0.488, label="GROUND",
            options=list(GROUND_PRESETS),
            active_index=list(GROUND_PRESETS).index(self.ground_name))
        self.balun_radio = self._make_radio(
            position=[0.15, 0.503, 0.075, 0.105], label_y=0.615, label="BALUN",
            options=[f"{ratio}:1" for ratio in BALUN_RATIOS],
            active_index=BALUN_RATIOS.index(self.balun_ratio))
        judge_options = list(JudgeAt)
        self.judge_radio = self._make_radio(
            position=[0.15, 0.393, 0.085, 0.085], label_y=0.488,
            label="JUDGE BANDS AT",
            options=[mode.label for mode in judge_options],
            active_index=judge_options.index(self.judge_at))
        for option_label in self.judge_radio.labels:
            option_label.set_fontsize(8)

    def _make_radio(self, position: list[float], label_y: float, label: str,
                    options: list[str], active_index: int) -> RadioButtons:
        self.figure.text(position[0], label_y, label, fontsize=8,
                         fontweight="bold", color=LABEL_GRAY)
        radio_axes = self.figure.add_axes(position)
        radio_axes.set_facecolor("#161b22")
        radio = RadioButtons(radio_axes, options, active=active_index,
                             activecolor=ACCENT_ORANGE)
        radio.on_clicked(self._on_control_changed)
        return radio

    def _build_band_checks(self) -> None:
        """Two five-band checkbox columns choosing which bands must pass."""
        self.figure.text(0.045, 0.377, "BANDS THAT MUST PASS", fontsize=8,
                         fontweight="bold", color=LABEL_GRAY)
        half = len(BANDS) // 2
        self.band_checks_left = self._make_band_checks(
            position=[0.045, 0.245, 0.085, 0.125], bands=BANDS[:half])
        self.band_checks_right = self._make_band_checks(
            position=[0.145, 0.245, 0.085, 0.125], bands=BANDS[half:])

    def _make_band_checks(self, position: list[float],
                          bands: tuple) -> CheckButtons:
        check_axes = self.figure.add_axes(position)
        check_axes.set_facecolor("#161b22")
        checks = CheckButtons(
            check_axes, [band.name for band in bands],
            actives=[band.name in self.selected_band_names for band in bands])
        for check_label in checks.labels:
            check_label.set_fontsize(8)
        checks.on_clicked(self._on_control_changed)
        return checks

    def _build_optimizer_panel(self) -> None:
        button_axes = self.figure.add_axes([0.045, 0.19, 0.18, 0.038])
        self.optimize_button = Button(button_axes, "Find best configurations",
                                      color="#21262d", hovercolor="#30363d")
        self.optimize_button.label.set_fontweight("bold")
        self.optimize_button.on_clicked(self._on_optimize_clicked)

        self.configs_axes = self.figure.add_axes([0.03, 0.012, 0.225, 0.165])
        self.configs_axes.axis("off")
        self._render_best_configs(configs=None)

    def _build_chart_axes(self) -> None:
        grid = self.figure.add_gridspec(2, 2, left=0.31, right=0.965, top=0.90,
                                        bottom=0.065, hspace=0.38, wspace=0.24)
        self.swr_axes = self.figure.add_subplot(grid[0, 0])
        self.efficiency_axes = self.figure.add_subplot(grid[0, 1])
        self.heatmap_axes = self.figure.add_subplot(grid[1, 0])
        self.sweep_axes = self.figure.add_subplot(grid[1, 1])

        heatmap_norm = matplotlib.colors.Normalize(vmin=1.0,
                                                   vmax=self.HEATMAP_MAX_SWR)
        self._heatmap_norm = heatmap_norm
        heatmap_colors = matplotlib.cm.ScalarMappable(norm=heatmap_norm,
                                                      cmap="RdYlGn_r")
        self.figure.colorbar(heatmap_colors, ax=self.heatmap_axes,
                             label=f"SWR (clamped at {self.HEATMAP_MAX_SWR:.0f})")

    # ── Widget callbacks ─────────────────────────────────────────────────

    def _on_control_changed(self, _value: object) -> None:
        self._refresh_timer.stop()
        self._refresh_timer.start()

    def _on_optimize_clicked(self, _event: object) -> None:
        self._read_controls()
        self._show_busy("Optimizing: sweeping antenna and feed line lengths ...")
        ground = GROUND_PRESETS[self.ground_name]

        def feedpoint_supplier(antenna_length_ft: float) -> list[complex]:
            return self.cache.impedances(antenna_length_ft, self.height_ft, ground)

        optimizer = ConfigurationOptimizer(
            feedpoint_supplier, self.balun_ratio, max_swr=self.max_swr,
            required_band_names=self.selected_band_names,
            judge_at=self.judge_at)
        best_configs = optimizer.find_best_configs(top_count=self.OPTIMIZER_TOP_COUNT)
        self._render_best_configs(best_configs)
        self._refresh_now()

    def _on_config_picked(self, event: object) -> None:
        config = self._config_text_map.get(event.artist)
        if config is None:
            return
        # set_val / set_active fire the change callbacks, which debounce
        # into a single refresh
        self.antenna_slider.set_val(config.antenna_length_ft)
        self.feed_slider.set_val(config.feed_length_ft)
        self.z0_radio.set_active(FEED_IMPEDANCES.index(config.feed_z0))

    # ── Analysis and refresh ─────────────────────────────────────────────

    def _read_controls(self) -> None:
        self.antenna_length_ft = float(self.antenna_slider.val)
        self.feed_length_ft = float(self.feed_slider.val)
        self.height_ft = float(self.height_slider.val)
        self.feed_z0 = FEED_IMPEDANCES[
            [f"{z0:.0f} Ω" for z0 in FEED_IMPEDANCES].index(
                self.z0_radio.value_selected)]
        self.balun_ratio = int(self.balun_radio.value_selected.split(":")[0])
        self.ground_name = self.ground_radio.value_selected
        self.max_swr = float(self.max_swr_slider.val)
        self.judge_at = next(mode for mode in JudgeAt
                             if mode.label == self.judge_radio.value_selected)
        check_states = (self.band_checks_left.get_status()
                        + self.band_checks_right.get_status())
        selected = tuple(band.name for band, checked
                         in zip(BANDS, check_states) if checked)
        # an empty selection would make every config "pass"; treat it as all
        self.selected_band_names = selected or tuple(band.name for band in BANDS)

    def _refresh_now(self) -> None:
        self._read_controls()
        ground = GROUND_PRESETS[self.ground_name]
        needs_nec_runs = not all(
            self.cache.is_cached(self.antenna_length_ft, sweep_height, ground)
            for sweep_height in (*self.SWEEP_HEIGHTS_FT, self.height_ft))
        if needs_nec_runs:
            self._show_busy("Running NEC2 ...")

        results = self._band_results(self.height_ft, ground)
        sweep_swrs = self._height_sweep_swrs(ground)

        self._update_status(results)
        self._update_swr_axes(results)
        self._update_efficiency_axes(results)
        self._update_heatmap_axes(results)
        self._update_sweep_axes(sweep_swrs)
        self.figure.canvas.draw_idle()

    def _show_busy(self, message: str) -> None:
        self.status_text.set_text(message)
        self.status_text.set_color(ACCENT_YELLOW)
        self.figure.canvas.draw()
        self.figure.canvas.flush_events()

    def _band_results(self, height_ft: float,
                      ground: GroundParameters) -> list[BandResult]:
        feedpoint_impedances = self.cache.impedances(self.antenna_length_ft,
                                                     height_ft, ground)
        feed_line = LadderLine(self.feed_z0, self.feed_length_ft)
        return [analyze_band(band, band_samples, feed_line, self.balun_ratio,
                             self.max_swr, self.judge_at)
                for band, band_samples
                in zip(BANDS, group_impedances_by_band(feedpoint_impedances))]

    def _height_sweep_swrs(self, ground: GroundParameters) -> list[list[float]]:
        """SWR per band at each sweep height, as rows indexed like BANDS."""
        per_band_swrs: list[list[float]] = [[] for _ in BANDS]
        for sweep_height in self.SWEEP_HEIGHTS_FT:
            for band_index, result in enumerate(
                    self._band_results(float(sweep_height), ground)):
                per_band_swrs[band_index].append(min(result.swr, 100.0))
        return per_band_swrs

    # ── Chart updates ────────────────────────────────────────────────────

    def _update_status(self, results: list[BandResult]) -> None:
        considered = [result for result in results
                      if result.band.name in self.selected_band_names]
        max_swr = max(result.swr for result in considered)
        min_resistance = min(result.min_tuner_resistance
                             for result in considered)
        worst_efficiency = min(result.efficiency_pct for result in considered)
        failing_bands = [result.band.name for result in considered
                         if not result.passes]
        stressed_bands = [result.band.name for result in considered
                          if result.balun_stress]
        scope_word = ("ALL BANDS" if len(considered) == len(BANDS)
                      else "SELECTED BANDS")
        judge_phrase = self.judge_at.phrase.upper()
        if not failing_bands:
            self.status_text.set_text(
                f"{scope_word} PASS {judge_phrase}  (SWR ≤ {self.max_swr:g}, "
                f"R ≥ {MIN_TUNER_RESISTANCE_OHMS:.0f} Ω)")
            self.status_text.set_color(ACCENT_GREEN)
        else:
            self.status_text.set_text(
                f"FAILING {judge_phrase}: {', '.join(failing_bands)}")
            self.status_text.set_color(ACCENT_RED)
        max_swr_text = ">100" if max_swr > 100 else f"{max_swr:.1f}"
        stress_text = (f"  |  Balun stress: {', '.join(stressed_bands)}"
                       if stressed_bands else "")
        self.detail_text.set_text(
            f"Max SWR {max_swr_text}:1  |  Min R {min_resistance:.1f} Ω  |  "
            f"Worst efficiency {worst_efficiency:.0f}%  |  "
            f"{self.antenna_length_ft:.0f} ft doublet at {self.height_ft:.0f} ft, "
            f"{self.feed_length_ft:.0f} ft of {self.feed_z0:.0f} Ω line, "
            f"{self.balun_ratio}:1 balun, {self.ground_name.lower()} ground"
            f"{stress_text}")

    def _update_swr_axes(self, results: list[BandResult]) -> None:
        axes = self.swr_axes
        axes.clear()
        bar_ceiling = max(15.0, self.max_swr * 1.25)
        band_names = [result.band.name for result in results]
        clamped_swrs = [min(result.swr, bar_ceiling) for result in results]
        bar_colors = [swr_color(result.swr, self.max_swr) for result in results]
        bars = axes.bar(band_names, clamped_swrs, color=bar_colors, alpha=0.9)
        axes.axhline(self.max_swr, color=ACCENT_RED, linestyle="--", linewidth=1.2)
        for bar_index, (bar_patch, result) in enumerate(zip(bars, results)):
            dimmed = result.band.name not in self.selected_band_names
            if dimmed:
                bar_patch.set_alpha(0.25)
            label = ">100" if result.swr > 100 else f"{result.swr:.1f}"
            axes.text(bar_index, min(result.swr, bar_ceiling) + 0.3, label,
                      ha="center", fontsize=9, fontweight="bold",
                      alpha=0.35 if dimmed else 1.0,
                      color=swr_color(result.swr, self.max_swr))
            if not result.passes_resistance:
                axes.text(bar_index, 0.4,
                          f"R={result.min_tuner_resistance:.0f}Ω",
                          ha="center", fontsize=7, fontweight="bold",
                          alpha=0.35 if dimmed else 1.0, color="white")
        axes.set_ylim(0, bar_ceiling * 1.12)
        axes.set_ylabel("SWR at tuner (vs 50 Ω)", fontsize=9)
        axes.set_title(f"SWR by band after {self.balun_ratio}:1 balun", fontsize=10)

    def _update_efficiency_axes(self, results: list[BandResult]) -> None:
        axes = self.efficiency_axes
        axes.clear()
        band_names = [result.band.name for result in results]
        efficiencies = [result.efficiency_pct for result in results]
        bar_colors = [efficiency_color(value) for value in efficiencies]
        axes.bar(band_names, [100] * len(results), color="white", alpha=0.05)
        bars = axes.bar(band_names, efficiencies, color=bar_colors, alpha=0.9)
        axes.axhline(50, color=ACCENT_ORANGE, linestyle="--", linewidth=1.2)
        for bar_index, (bar_patch, result) in enumerate(zip(bars, results)):
            dimmed = result.band.name not in self.selected_band_names
            if dimmed:
                bar_patch.set_alpha(0.25)
            axes.text(bar_index, result.efficiency_pct + 3,
                      f"{result.efficiency_pct:.0f}%", ha="center", fontsize=9,
                      fontweight="bold", alpha=0.35 if dimmed else 1.0,
                      color=efficiency_color(result.efficiency_pct))
            axes.text(bar_index, max(result.efficiency_pct / 2, 5),
                      f"{result.total_loss_db:.1f}dB", ha="center", fontsize=7,
                      alpha=0.35 if dimmed else 1.0,
                      color="black" if result.efficiency_pct > 15 else "white")
        axes.set_ylim(0, 115)
        axes.set_ylabel("Power delivered (%)", fontsize=9)
        axes.set_title("Efficiency (line + tuner loss)", fontsize=10)

    def _update_heatmap_axes(self, results: list[BandResult]) -> None:
        axes = self.heatmap_axes
        axes.clear()
        swr_grid = []
        for feed_length in self.HEATMAP_FEED_LENGTHS_FT:
            trial_line = LadderLine(self.feed_z0, float(feed_length))
            swr_row = []
            for result in results:
                swr = max(
                    swr_from_impedance(
                        trial_line.transform_to_input(z_feedpoint, freq)
                        / self.balun_ratio, TUNER_REFERENCE_OHMS)
                    for freq, z_feedpoint in result.judged_samples)
                swr_row.append(min(swr, self.HEATMAP_MAX_SWR))
            swr_grid.append(swr_row)
        axes.pcolormesh(range(len(BANDS)), self.HEATMAP_FEED_LENGTHS_FT, swr_grid,
                        cmap="RdYlGn_r", norm=self._heatmap_norm,
                        shading="nearest")
        axes.axhline(self.feed_length_ft, color=ACCENT_BLUE, linewidth=1.4,
                     linestyle="--")
        axes.set_xticks(range(len(BANDS)))
        axes.set_xticklabels([band.name for band in BANDS], fontsize=8)
        axes.set_ylabel("Feed line length (ft)", fontsize=9)
        axes.set_title("SWR vs feed line length", fontsize=10)

    def _update_sweep_axes(self, per_band_swrs: list[list[float]]) -> None:
        axes = self.sweep_axes
        axes.clear()
        for band, band_swrs in zip(BANDS, per_band_swrs):
            line_alpha = (1.0 if band.name in self.selected_band_names
                          else 0.2)
            axes.plot(self.SWEEP_HEIGHTS_FT, band_swrs, marker="o",
                      markersize=2.5, linewidth=1.3, label=band.name,
                      alpha=line_alpha)
        axes.axhline(self.max_swr, color=ACCENT_RED, linestyle="--", linewidth=1.0)
        axes.axvline(self.height_ft, color=ACCENT_BLUE, linestyle=":",
                     linewidth=1.2)
        axes.set_yscale("log")
        use_plain_swr_ticks(axes)
        axes.set_xlabel("Antenna height (ft)", fontsize=9)
        axes.set_ylabel("SWR at tuner (log)", fontsize=9)
        axes.set_title("SWR vs antenna height", fontsize=10)
        axes.legend(ncols=4, fontsize=7, loc="upper right")
        axes.grid(True, which="both", alpha=0.2)

    def _render_best_configs(self,
                             configs: list[ConfigurationResult] | None) -> None:
        axes = self.configs_axes
        axes.clear()
        axes.axis("off")
        self._config_text_map.clear()
        axes.text(0.0, 0.97, "TOP CONFIGURATIONS", fontsize=8, fontweight="bold",
                  color=LABEL_GRAY, transform=axes.transAxes, va="top")
        if configs is None:
            axes.text(0.0, 0.88, "Click the button above to sweep\n"
                      "antenna and feed line lengths\n"
                      "at the current height, balun,\nand ground settings.",
                      fontsize=8, color=LABEL_GRAY, transform=axes.transAxes,
                      va="top")
            return
        if not configs:
            axes.text(0.0, 0.88, "No all-band configuration found.\n"
                      "Try a different balun or height.",
                      fontsize=8, color=ACCENT_RED, transform=axes.transAxes,
                      va="top")
            return
        axes.text(0.0, 0.90, "(ranked by worst-band efficiency — click to load)",
                  fontsize=7, color=LABEL_GRAY, transform=axes.transAxes, va="top")
        for rank, config in enumerate(configs, start=1):
            line_y = 0.84 - (rank - 1) * 0.105
            summary = (f"{rank}. {config.antenna_length_ft:.0f} ft ant, "
                       f"{config.feed_length_ft:.0f} ft {config.feed_z0:.0f} Ω "
                       f"— SWR ≤ {config.max_swr:.1f}, "
                       f"eff ≥ {config.worst_efficiency_pct:.0f}%")
            config_text = axes.text(0.0, line_y, summary, fontsize=8,
                                    color="#e8e8e8", transform=axes.transAxes,
                                    va="top", picker=True)
            self._config_text_map[config_text] = config


if __name__ == "__main__":
    sys.exit(main())
