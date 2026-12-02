#!/usr/bin/env python3
"""Local HTTP bridge between the React UI and the NEC2 engine.

Serves the NEC2-backed React app (``doublet-antenna-analyzer-nec2.html``)
and four JSON endpoints, using only the Python standard library:

- ``GET /api/feedpoint?length=&height=&ground=`` — per-band feedpoint
  impedances for one doublet geometry at every ``Band.sample_freqs``
  frequency, plus, for each JudgeAt choice, the indices of the samples
  that decide pass/fail
- ``GET /api/height-sweep?length=&ground=`` — the same per-band data at
  10-100 ft in 5 ft steps, batched into one response
- ``GET /api/optimize?height=&balun=&ground=[&z0=][&maxswr=][&bands=]
  [&judge=][&antmax=][&feedmin=][&feedmax=]`` — server-side antenna/feed
  line sweep returning the top configurations; the optional ``z0``
  restricts the sweep to one line impedance (otherwise all impedances are
  searched), ``maxswr`` sets the per-band SWR acceptance limit (default
  10), ``bands`` is a comma-separated list of the bands that must pass
  (default: all analyzed bands), ``judge`` picks the frequencies that
  decide pass/fail (cw, phone, both, or band; default both), and
  ``antmax``/``feedmin``/``feedmax`` bound the swept antenna and feed line
  lengths to what a site can accommodate
- ``GET /api/pattern?length=&height=&ground=`` — far-field radiation
  pattern cuts for every band at its center frequency

All NEC2 work goes through a shared FeedpointCache, so repeated queries for
the same geometry are instant. nec2c calls are serialized with a lock, which
also makes the cache safe under the threading HTTP server.
"""
from __future__ import annotations

import argparse
import json
import sys
import threading
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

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
    SWR_LIMIT,
    ConfigurationOptimizer,
    FeedpointCache,
    GroundParameters,
    JudgeAt,
    PatternCache,
    group_impedances_by_band,
    parse_band_names,
    pattern_cuts,
    resolve_nec2c,
)

DEFAULT_PORT = 8080
MIN_ANTENNA_LENGTH_FT = 10.0
MAX_ANTENNA_LENGTH_FT = 300.0


def main() -> int:
    args = _parse_args()
    nec2c_path = resolve_nec2c(args.nec2c)
    if nec2c_path is None:
        print(f"error: nec2c executable not found ({args.nec2c!r}); "
              "install it with: sudo apt install nec2c", file=sys.stderr)
        return 1
    html_path = args.html.resolve()
    if not html_path.is_file():
        print(f"error: UI file not found: {html_path}", file=sys.stderr)
        return 1

    cache = FeedpointCache(wire_radius_m=args.wire_radius_mm / 1000.0,
                           nec2c_path=nec2c_path)
    pattern_cache = PatternCache(wire_radius_m=args.wire_radius_mm / 1000.0,
                                 nec2c_path=nec2c_path)
    AnalyzerRequestHandler.service = Nec2Service(cache, pattern_cache)
    AnalyzerRequestHandler.html_path = html_path

    server = ThreadingHTTPServer((args.host, args.port), AnalyzerRequestHandler)
    print(f"Doublet analyzer at http://{args.host}:{args.port}/  (Ctrl+C to stop)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    return 0


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Serve the NEC2-backed doublet analyzer web UI.")
    parser.add_argument("--host", default="127.0.0.1",
                        help="bind address (default 127.0.0.1)")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT,
                        help=f"listen port (default {DEFAULT_PORT})")
    parser.add_argument("--html", type=Path,
                        default=Path(__file__).parent /
                        "doublet-antenna-analyzer-nec2.html",
                        help="path to the web UI HTML file")
    parser.add_argument("--wire-radius-mm", type=float, default=1.0,
                        help="antenna wire radius in mm (default 1.0)")
    parser.add_argument("--nec2c", default="nec2c",
                        help="path to the nec2c executable")
    return parser.parse_args()


class Nec2Service:
    """Thread-safe NEC2 query layer shared by all HTTP requests."""

    SWEEP_HEIGHTS_FT = tuple(range(int(MIN_HEIGHT_FT), int(MAX_HEIGHT_FT) + 1, 5))
    OPTIMIZER_TOP_COUNT = 20

    def __init__(self, cache: FeedpointCache,
                 pattern_cache: PatternCache) -> None:
        self._cache = cache
        self._pattern_cache = pattern_cache
        self._nec_lock = threading.Lock()

    def feedpoint(self, params: dict[str, str]) -> dict:
        length = _float_param(params, "length",
                              MIN_ANTENNA_LENGTH_FT, MAX_ANTENNA_LENGTH_FT)
        height = _float_param(params, "height", MIN_HEIGHT_FT, MAX_HEIGHT_FT)
        ground = _ground_param(params)
        return {"bands": self._band_payload(length, height, ground)}

    def height_sweep(self, params: dict[str, str]) -> dict:
        length = _float_param(params, "length",
                              MIN_ANTENNA_LENGTH_FT, MAX_ANTENNA_LENGTH_FT)
        ground = _ground_param(params)
        sweep_entries = [
            {"height": sweep_height,
             "bands": self._band_payload(length, float(sweep_height), ground)}
            for sweep_height in self.SWEEP_HEIGHTS_FT]
        return {"heights": sweep_entries}

    def optimize(self, params: dict[str, str]) -> dict:
        height = _float_param(params, "height", MIN_HEIGHT_FT, MAX_HEIGHT_FT)
        balun_ratio = _balun_param(params)
        ground = _ground_param(params)
        feed_impedances = _feed_impedances_param(params)
        max_swr = _max_swr_param(params)
        required_bands = _bands_param(params)
        judge_at = _judge_param(params)
        max_antenna, min_feed, max_feed = _site_limit_params(params)

        def feedpoint_supplier(antenna_length_ft: float) -> list[complex]:
            return self._impedances(antenna_length_ft, height, ground)

        optimizer = ConfigurationOptimizer(feedpoint_supplier, balun_ratio,
                                           feed_impedances, max_swr,
                                           required_bands,
                                           max_antenna_ft=max_antenna,
                                           min_feed_ft=min_feed,
                                           max_feed_ft=max_feed,
                                           judge_at=judge_at)
        configs = optimizer.find_best_configs(top_count=self.OPTIMIZER_TOP_COUNT)
        return {"configs": [
            {"antLen": config.antenna_length_ft,
             "feedLen": config.feed_length_ft,
             "z0": config.feed_z0,
             "maxSWR": config.max_swr,
             "worstEff": config.worst_efficiency_pct,
             "bands": [{"band": result.band.name, "swr": result.swr}
                       for result in config.band_results]}
            for config in configs]}

    def pattern(self, params: dict[str, str]) -> dict:
        length = _float_param(params, "length",
                              MIN_ANTENNA_LENGTH_FT, MAX_ANTENNA_LENGTH_FT)
        height = _float_param(params, "height", MIN_HEIGHT_FT, MAX_HEIGHT_FT)
        ground = _ground_param(params)
        with self._nec_lock:
            patterns = self._pattern_cache.patterns(length, height, ground)
        payload = []
        for band, pattern in zip(BANDS, patterns):
            cuts = pattern_cuts(pattern)
            payload.append({
                "band": band.name,
                "fMHz": band.center_mhz,
                "maxGainDbi": round(cuts.max_gain_dbi, 2),
                "takeoffElDeg": cuts.takeoff_elevation_deg,
                "azCutElDeg": cuts.azimuth_cut_elevation_deg,
                "elCutAzDeg": cuts.elevation_cut_azimuth_deg,
                "azimuth": [{"az": az, "gain": round(gain, 2)}
                            for az, gain in zip(cuts.azimuth_deg,
                                                cuts.azimuth_gain_dbi)],
                "elevation": [{"el": el, "gain": round(gain, 2)}
                              for el, gain in zip(cuts.elevation_deg,
                                                  cuts.elevation_gain_dbi)],
            })
        return {"patterns": payload}

    def _band_payload(self, length_ft: float, height_ft: float,
                      ground: GroundParameters) -> list[dict]:
        """Per-band feedpoint data: every sample, and which ones each JudgeAt uses.

        ``judged`` maps each JudgeAt value to indices into ``samples``, so
        the browser applies the same pass/fail frequencies as the engine
        without comparing floats or duplicating the band table.
        """
        impedances = self._impedances(length_ft, height_ft, ground)
        payload = []
        for band, band_samples in zip(BANDS,
                                      group_impedances_by_band(impedances)):
            payload.append({
                "band": band.name,
                "samples": [{"f": freq, "r": z_sample.real, "x": z_sample.imag}
                            for freq, z_sample in band_samples],
                "judged": {mode.value: [band.sample_freqs.index(freq)
                                        for freq in band.judged_freqs(mode)]
                           for mode in JudgeAt},
            })
        return payload

    def _impedances(self, length_ft: float, height_ft: float,
                    ground: GroundParameters) -> list[complex]:
        with self._nec_lock:
            return self._cache.impedances(length_ft, height_ft, ground)


def _float_param(params: dict[str, str], name: str, minimum: float,
                 maximum: float) -> float:
    if name not in params:
        raise ValueError(f"missing query parameter '{name}'")
    value = float(params[name])
    if not minimum <= value <= maximum:
        raise ValueError(f"{name} must be between {minimum:g} and {maximum:g}")
    return value


def _ground_param(params: dict[str, str]) -> GroundParameters:
    name = params.get("ground", "Average").capitalize()
    if name not in GROUND_PRESETS:
        raise ValueError(f"ground must be one of {', '.join(GROUND_PRESETS)}")
    return GROUND_PRESETS[name]


def _balun_param(params: dict[str, str]) -> int:
    ratio = int(params.get("balun", "4"))
    if ratio not in BALUN_RATIOS:
        raise ValueError(f"balun must be one of {BALUN_RATIOS}")
    return ratio


def _feed_impedances_param(params: dict[str, str]) -> tuple[float, ...]:
    """Optional z0 constraint for the optimizer; absent means all impedances."""
    if "z0" not in params:
        return FEED_IMPEDANCES
    feed_z0 = float(params["z0"])
    if feed_z0 not in FEED_IMPEDANCES:
        allowed = ", ".join(f"{z0:g}" for z0 in FEED_IMPEDANCES)
        raise ValueError(f"z0 must be one of {allowed}")
    return (feed_z0,)


def _max_swr_param(params: dict[str, str]) -> float:
    """Optional per-band SWR acceptance limit; defaults to the classic 10."""
    if "maxswr" not in params:
        return SWR_LIMIT
    max_swr = float(params["maxswr"])
    if not MIN_SWR_LIMIT <= max_swr <= MAX_SWR_LIMIT:
        raise ValueError(
            f"maxswr must be between {MIN_SWR_LIMIT:g} and {MAX_SWR_LIMIT:g}")
    return max_swr


def _bands_param(params: dict[str, str]) -> tuple[str, ...] | None:
    """Optional comma-separated bands that must pass; absent means all."""
    if "bands" not in params:
        return None
    return parse_band_names(params["bands"])


def _judge_param(params: dict[str, str]) -> JudgeAt:
    """Optional pass/fail frequencies; absent means CW + phone."""
    try:
        return JudgeAt(params.get("judge", DEFAULT_JUDGE_AT.value))
    except ValueError as exc:
        allowed = ", ".join(mode.value for mode in JudgeAt)
        raise ValueError(f"judge must be one of {allowed}") from exc


def _site_limit_params(
        params: dict[str, str]) -> tuple[float | None, float | None,
                                         float | None]:
    """Optional antenna/feed length site limits for the optimizer sweep."""
    antenna_grid = ConfigurationOptimizer.ANTENNA_LENGTHS_FT
    feed_grid = ConfigurationOptimizer.FEED_LENGTHS_FT
    max_antenna = _optional_float_param(params, "antmax",
                                        antenna_grid[0], antenna_grid[-1])
    min_feed = _optional_float_param(params, "feedmin",
                                     feed_grid[0], feed_grid[-1])
    max_feed = _optional_float_param(params, "feedmax",
                                     feed_grid[0], feed_grid[-1])
    if (min_feed is not None and max_feed is not None
            and min_feed > max_feed):
        raise ValueError("feedmin must not exceed feedmax")
    return max_antenna, min_feed, max_feed


def _optional_float_param(params: dict[str, str], name: str, minimum: float,
                          maximum: float) -> float | None:
    if name not in params:
        return None
    value = float(params[name])
    if not minimum <= value <= maximum:
        raise ValueError(f"{name} must be between {minimum:g} and {maximum:g}")
    return value


class AnalyzerRequestHandler(BaseHTTPRequestHandler):
    """Routes the UI page and /api/* requests to the shared Nec2Service."""

    service: Nec2Service
    html_path: Path

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        params = {key: values[0] for key, values
                  in urllib.parse.parse_qs(parsed.query).items()}
        try:
            if parsed.path in ("/", "/index.html"):
                self._send_html()
            elif parsed.path == "/api/feedpoint":
                self._send_json(self.service.feedpoint(params))
            elif parsed.path == "/api/height-sweep":
                self._send_json(self.service.height_sweep(params))
            elif parsed.path == "/api/optimize":
                self._send_json(self.service.optimize(params))
            elif parsed.path == "/api/pattern":
                self._send_json(self.service.pattern(params))
            else:
                self.send_error(404, "unknown path")
        except ValueError as exc:
            self._send_json({"error": str(exc)}, status=400)
        except RuntimeError as exc:
            self._send_json({"error": f"NEC2 failure: {exc}"}, status=500)

    def _send_html(self) -> None:
        body = self.html_path.read_bytes()
        self._send_bytes(body, "text/html; charset=utf-8")

    def _send_json(self, payload: dict, status: int = 200) -> None:
        body = json.dumps(payload).encode("utf-8")
        self._send_bytes(body, "application/json", status)

    def _send_bytes(self, body: bytes, content_type: str,
                    status: int = 200) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


if __name__ == "__main__":
    sys.exit(main())
