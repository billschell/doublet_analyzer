# Doublet Antenna Analyzer (NEC2)

Models a center-fed horizontal doublet fed with ladder line through a balun
into a 50 Ω T-network tuner. NEC2 (`nec2c`) computes the feedpoint
impedance over real ground; a transmission-line model carries it through
the feed line, balun, and tuner to report SWR, loss, efficiency, and
pass/fail for each band from 160m to 6m. The analyzer also computes
far-field radiation patterns and searches antenna and feed line lengths for
the best configurations.

Three front ends share one engine (`doublet_analyzer.py`):

| Front end | Start it with | Use it for |
|---|---|---|
| Web UI | `python3 doublet_server.py`, then open http://localhost:8080/ | Interactive exploration, the optimizer with site limits, radiation patterns |
| Dashboard | `python3 doublet_dashboard.py` | Interactive matplotlib window, no browser |
| Batch CLI | `python3 doublet_analyzer.py` | Text tables and PNG plots for one configuration |

All three start on the same reference antenna; see
[Default configuration](#default-configuration).

## Requirements

- `nec2c` (`sudo apt install nec2c`)
- Python 3.10+ with `matplotlib`
- Web UI only: a browser with internet access (the page loads React and
  Babel from cdnjs)

## Files

| File | Contents |
|---|---|
| `doublet_analyzer.py` | Engine (NEC2 model, feed line, balun, tuner, optimizer) and the batch CLI |
| `doublet_server.py` | Standard-library HTTP server for the web UI and the NEC2 JSON API |
| `doublet-antenna-analyzer-nec2.html` | Web UI (React), served by `doublet_server.py` |
| `doublet_dashboard.py` | Matplotlib dashboard |
| `doublet-antenna-analyzer-new.html` | Standalone React page using an analytical dipole approximation instead of NEC2; not used by the other files |
| `plots/` | Default output directory for the batch CLI's PNGs |

## How the model works

### Antenna

A single straight, horizontal, center-fed copper wire 10-100 ft above
Sommerfeld-Norton real ground (NEC2 `GN 2`). The wire is divided into an
odd number of segments, each no longer than λ/40 at 54 MHz (11 to 301
segments), and carries an `LD 5` conductivity load for copper
(5.8×10⁷ S/m). Wire radius defaults to 1 mm (`--wire-radius-mm`).

| Ground | εr | σ (S/m) |
|---|---|---|
| Poor | 5 | 0.001 |
| Average (default) | 13 | 0.005 |
| Good | 20 | 0.0303 |

The web UI and dashboard use these presets; the batch CLI accepts any
values through `--ground-epsilon` and `--ground-sigma`.

### Bands and judged frequencies

Every NEC2 run covers each band's allocation edges and center plus a
typical CW / digital frequency and a typical phone (SSB) frequency (US
allocations, MHz):

| Band | Low | Center | High | CW / Digital | Phone |
|---|---|---|---|---|---|
| 160m | 1.8 | 1.9 | 2.0 | 1.820 | 1.900 |
| 80m | 3.5 | 3.75 | 4.0 | 3.550 | 3.850 |
| 40m | 7.0 | 7.15 | 7.3 | 7.040 | 7.200 |
| 30m | 10.1 | 10.125 | 10.15 | 10.120 | — |
| 20m | 14.0 | 14.175 | 14.35 | 14.040 | 14.250 |
| 17m | 18.068 | 18.118 | 18.168 | 18.085 | 18.140 |
| 15m | 21.0 | 21.225 | 21.45 | 21.050 | 21.350 |
| 12m | 24.89 | 24.94 | 24.99 | 24.905 | 24.960 |
| 10m | 28.0 | 28.85 | 29.7 | 28.050 | 28.400 |
| 6m | 50.0 | 52.0 | 54.0 | 50.090 | 50.150 |

A **judge-at** setting chooses which of those frequencies decide whether
a band passes:

| Setting | Judged frequencies |
|---|---|
| CW / Digital | the CW / digital frequency |
| Phone | the phone frequency |
| CW + Phone (default) | both; the band passes only if both do |
| Whole Band | the low edge, center, and high edge |

30m has no phone allocation, so Phone and CW + Phone judge it at its CW
frequency. The tuner is retuned whenever you change frequency, so the
operating-frequency settings ask whether it can match where you
transmit; Whole Band asks whether the band stays within limits from edge
to edge.

- SWR and pass/fail use the **worst** judged frequency; line loss, tuner
  loss, and efficiency come from the least efficient one.
- Tables show the SWR at each judged frequency (`2.6/1.8` for CW +
  Phone) or, for Whole Band, the range across the band (`1.7-2.9`).
- Feedpoint and tuner impedances are shown at the judged frequency with
  the highest SWR, so they agree with the SWR shown.
- Switching the setting re-uses the cached NEC2 results; nothing is
  re-run.
- Radiation patterns are computed at band center only.

### Signal chain

At each sample frequency:

1. **Feed line transformation.** The feedpoint impedance is carried to the
   shack end with the lossy-line equation
   Zin = Z0 (ZL + Z0 tanh γl) / (Z0 + ZL tanh γl).
   Feed line lengths are physical (tape-measure) lengths; the velocity
   factor sets the electrical length. Matched loss scales with √f:

   | Z0 | Line type | Velocity factor | Matched loss at 1 MHz |
   |---|---|---|---|
   | 300 Ω | twinlead | 0.80 | 0.16 dB/100 ft |
   | 450 Ω | window line | 0.91 | 0.10 dB/100 ft |
   | 600 Ω | open-wire line | 0.97 | 0.07 dB/100 ft |

2. **Line loss under mismatch** uses the exact result
   10·log₁₀[(a² − |Γ|²) / (a(1 − |Γ|²))], where a is the matched-loss
   power ratio and Γ is the reflection coefficient at the feedpoint.
3. **Balun.** An ideal, lossless N:1 transformer (1, 2, 4, 6, or 9:1); the
   tuner sees the line's input impedance divided by N.
4. **SWR** is measured at the tuner input against 50 Ω (capped at 999).
5. **Tuner loss** estimates a T-network with unloaded Q of 100:
   loss = 10·log₁₀[(1 + Q/Qu)^1.5], where Q is the root-sum-square of the
   L-network Q needed for the resistance step and the Q needed to cancel
   the reactance. The estimate is capped at 20 dB.
6. **Efficiency** is the share of transmitter power reaching the antenna
   after line and tuner loss: 100 × 10^(−total loss dB / 10).

### Pass/fail

A band **passes** when, at every judged frequency:

- the SWR at the tuner is at or below the max SWR setting (1-30, default
  10), and
- the resistance after the balun is at least 15 Ω (below that the tuner
  needs a high-Q match that turns power into heat).

A band is flagged for **balun stress** (⚡ in the web UI, `B!` in batch
tables) when any sample presents |Z| > 2000 Ω or R < 10 Ω at the balun
input. A flagged band can still pass; the flag means a real balun is
likely to heat at that impedance.

In the web UI and dashboard, only the bands selected as **must pass**
decide the overall status and constrain the optimizer. The other bands are
still analyzed and charted (dimmed in the web UI).

### Optimizer

Searches every combination of:

- antenna length 10-260 ft in 2 ft steps (126 lengths),
- feed line length 10-150 ft in 2 ft steps (71 lengths),
- line impedance 300, 450, and 600 Ω,

at the chosen height, ground, balun, max SWR, and judge-at setting. NEC2
runs once per antenna length; the feed line and impedance variations
reuse that result. A configuration qualifies when every must-pass band
passes, and qualifying configurations are ranked by the efficiency of
their worst must-pass band. NEC2 time per antenna length grows with the
number of wire segments: about 0.5 s at 10 ft, 1.3 s at 92 ft, and 2.4 s
from about 140 ft up. A full search from a cold cache takes about 4
minutes; tighter site limits are much faster.

### Default configuration

Every front end starts on the ZS6BKW / G0GSF multiband doublet: 92 ft
doublet, 40 ft high, 40 ft of 450 Ω window line, 1:1 balun, average
ground. The model reproduces this published design's SWR near or under
2:1 at band center on 40, 20, 17, and 12m, with 10m close. That makes the
startup screen a sanity check: if it doesn't show that signature,
something is wrong.

Bands are judged at CW + Phone by default. The web UI and dashboard
start with 40m, 20m, 17m, and 12m selected as must-pass
(`ZS6BKW_RATED_BANDS` in `doublet_analyzer.py`), so they open with every
selected band passing. 10m is not selected because it fails at its CW
frequency (13.7:1 at 28.050 MHz).

## Web UI

```bash
python3 doublet_server.py          # then open http://localhost:8080/
```

Server options: `--host` (default `127.0.0.1`), `--port` (default 8080),
`--html` (page to serve), `--wire-radius-mm` (default 1.0), and `--nec2c`
(path to the executable).

The server runs NEC2 and the optimizer. The browser computes the feed
line, balun, SWR, and tuner loss from the feedpoint impedances it
receives.

**Controls**, shared by all tabs: antenna length (10-260 ft), feed line
length (10-150 ft), antenna height (10-100 ft), ground quality, feed line
impedance, balun ratio, max acceptable SWR (1-30 in 0.5 steps), **Judge
Each Band At** (CW / Digital, Phone, CW + Phone, Whole Band), and
must-pass band buttons. A header toggle switches every length between
feet and metres; in metric the sliders step 0.1 m, and all calculations
stay in feet, so results are the same either way.

### Explorer

SWR and efficiency bar charts by band, and a table with the NEC2
feedpoint impedance, the impedance after the balun, the SWR at each
judged frequency, line/tuner/total loss, and efficiency. Hover over an
SWR or impedance cell to see the frequencies it refers to. ⚡ marks balun
stress.

![Explorer tab: controls, pass/fail status, SWR and efficiency charts, and the impedance table](docs/images/explorer.png)

*The startup screen: the ZS6BKW reference antenna, judged at CW + Phone.*

### Best Configs

Runs the optimizer. The antenna and feed line sliders become site limits
(max antenna length, min and max feed line) that shrink the search. The
impedance buttons gain an **All** option that ranks across all three line
impedances; choosing a single impedance searches only that line. Nothing
runs until you press **Find best configurations**; the button shows the
search size and an estimated first-run time. **Cancel** stops the page
waiting, while the server finishes the sweep and caches it. Changing a
setting after a run shows a "settings changed" note instead of
re-running, and settings already computed in this session display
immediately. Click a result to load it into the Explorer tab. A warning
appears when the minimum feed line is shorter than the antenna height.

![Best Configs tab: site-limit sliders and the top 20 configurations](docs/images/best-configs.png)

*Site limits set to an antenna of at most 110 ft and 40-80 ft of feed
line, with 40/20/17/12m required.*

### Heatmap

Worst-case SWR for each band against feed line length, 10-150 ft in 2 ft
rows. Click a row to use that feed line length.

![Heatmap tab: SWR for each band against feed line length](docs/images/heatmap.png)

*The first rows of the table; it continues to 150 ft.*

### Height

SWR for each band against antenna height, 10-100 ft in 5 ft steps, on a
log scale.

### Patterns

Polar azimuth and elevation gain cuts for each band through the pattern
maximum (5° grid, rings every 10 dB), with maximum gain and takeoff
angle. A maximum at 85° elevation or higher is labeled NVIS; when it is
straight up, the azimuth cut is taken at 45° elevation instead.

![Patterns tab: 20m azimuth and elevation gain cuts](docs/images/patterns.png)

*The startup antenna on 20m: 10.2 dBi at 25° elevation.*

### Caching

The server keeps NEC2 results in memory, keyed by antenna
length and height (rounded to 0.1 ft) and ground; the browser also caches
responses. A new antenna length takes about 1-2 s; the Height tab's
sweep takes about 25 s for a new antenna length or ground. Repeats are
instant until the server restarts.

### JSON API

| Endpoint | Parameters | Returns |
|---|---|---|
| `GET /api/feedpoint` | `length` (10-300 ft), `height` (10-100 ft), `ground` | Per band: `samples` (`f`, `r`, `x`) at every frequency in the band table, and `judged`, which maps each judge-at value (`cw`, `phone`, `both`, `band`) to indices into `samples` |
| `GET /api/height-sweep` | `length`, `ground` | The same per-band data at each height from 10 to 100 ft in 5 ft steps |
| `GET /api/optimize` | `height`, `balun`, `ground`; optional `z0`, `maxswr` (1-30), `bands` (comma-separated must-pass list), `judge` (`cw`, `phone`, `both`, `band`), `antmax`, `feedmin`, `feedmax` (site limits within the search grid) | Top 20 configurations with per-band SWR |
| `GET /api/pattern` | `length`, `height`, `ground` | Per band at center frequency: maximum gain, takeoff angle, azimuth and elevation cuts |

`ground` is `Poor`, `Average` (default), or `Good`. For `/api/optimize`,
omitted options mean all three line impedances, SWR limit 10, all bands
required, judging at CW + phone (`both`), and no site limits; an omitted
`balun` defaults to 4. Invalid
parameters return HTTP 400 with `{"error": "..."}`; a nec2c failure
returns HTTP 500.

## Dashboard

```bash
python3 doublet_dashboard.py
```

A matplotlib window with:

- sliders for antenna length (10-260 ft), feed line length (10-150 ft),
  antenna height (10-100 ft), and max acceptable SWR (1-30)
- radio buttons for line impedance, balun ratio, ground quality, and
  "Judge bands at" (CW / Digital, Phone, CW + Phone, Whole Band)
- "Bands that must pass" checkboxes (clearing them all counts as all bands
  selected)
- four live charts: SWR by band, efficiency by band, SWR against feed line
  length, and SWR against antenna height
- a status line (pass/fail for the selected bands) and a detail line with
  max SWR, minimum resistance, worst efficiency, the configuration, and
  any balun-stress bands
- **Find best configurations**, which runs the optimizer over all three
  line impedances (no site limits) and lists the top 8; click one to load
  it into the controls. The window doesn't respond while the search runs.

Changing the antenna length or ground needs new NEC2 runs for the height
chart (about 25 s, as does the first draw); feed line, balun, SWR, and
judge-at changes reuse cached impedances and redraw immediately.

Options set the starting state: `--antenna-length`, `--feed-length`,
`--z0`, `--balun`, `--height`, `--ground {Poor,Average,Good}`,
`--max-swr`, `--judge-at {cw,phone,both,band}`, `--wire-radius-mm`, and
`--nec2c`.

## Batch CLI

```bash
# ZS6BKW defaults
python3 doublet_analyzer.py

# Different height, or a different system
python3 doublet_analyzer.py --height 35
python3 doublet_analyzer.py --antenna-length 64 --feed-length 94 --z0 600 --balun 4

# Relax the SWR limit, or judge only where you operate
python3 doublet_analyzer.py --max-swr 15
python3 doublet_analyzer.py --judge-at phone

# Search antenna and feed line lengths for the bands you need
python3 doublet_analyzer.py --optimize --bands 40m,20m,17m,12m
```

| Option | Default | Meaning |
|---|---|---|
| `--antenna-length` | 92 | Total doublet length (ft) |
| `--feed-length` | 40 | Ladder line length (ft) |
| `--z0` | 450 | Line impedance: 300, 450, or 600 Ω |
| `--balun` | 1 | Balun ratio N:1: 1, 2, 4, 6, or 9 |
| `--height` | 40 | Antenna height, 10-100 ft |
| `--max-swr` | 10 | SWR limit for a band to pass, 1-30 |
| `--judge-at` | `both` | Frequencies that decide pass/fail: `cw`, `phone`, `both`, or `band` |
| `--ground-epsilon` | 13 | Ground relative permittivity |
| `--ground-sigma` | 0.005 | Ground conductivity (S/m) |
| `--wire-radius-mm` | 1.0 | Antenna wire radius (mm) |
| `--no-height-sweep` | off | Skip the height table and plot |
| `--optimize` | off | Run the optimizer |
| `--bands` | all | Comma-separated bands that must pass in the optimizer |
| `--output-dir` | `plots` | Directory for the PNGs |
| `--nec2c` | `nec2c` | Path to the nec2c executable |

`--bands` affects only the optimizer. The band table and the summary
always judge all ten bands, so a default run lists the bands the ZS6BKW
isn't designed for (160, 80, 30, 15, 10, and 6m) as failing. Without
`--bands`, `--optimize` requires every band to pass, including 160m.

**Text output**

- the configuration being analyzed
- a band table: judged frequencies (or the band edges for Whole Band),
  feedpoint Z, tuner Z, SWR at each judged frequency, line/tuner/total
  loss, efficiency, and a flag (`ok`, `SWR!`, `lowR`, plus `B!` for balun
  stress)
- a summary: failing bands, max SWR, minimum resistance, worst
  efficiency, and balun-stress bands
- a radiation pattern summary: maximum gain, takeoff elevation, and
  azimuth for each band, with NVIS noted
- SWR against antenna height, 10-100 ft in 5 ft steps (unless
  `--no-height-sweep`)
- the top 20 configurations (with `--optimize`)

**Plots** in `--output-dir`:

- `swr_by_band.png`: SWR bars with the limit line
- `efficiency_by_band.png`: power delivered to the antenna, with total
  loss in dB
- `swr_heatmap.png`: worst-case SWR against feed line length (10-150 ft)
  for each band
- `swr_vs_height.png`: SWR against antenna height for each band
  (skipped with `--no-height-sweep`)
- `radiation_patterns.png`: polar azimuth and elevation cuts, all bands

A default run takes about 27 s, most of it the 19-height sweep.
`--optimize` adds a few minutes, because the batch tool runs NEC2 afresh
for every antenna length.

## Not modeled

- **Balun loss.** The balun is ideal; the stress flag is the only balun
  warning.
- **Common-mode current.** The feed line is not part of the NEC2 model, so
  feeder radiation, imbalance, and RF in the shack are not captured.
- **Real line characteristics.** Line impedance is nominal (real "450 Ω"
  window line often measures closer to 400 Ω), and loss and velocity
  factor are fixed published figures, so wet-line effects are not
  included.
- **Antenna shape.** The antenna is a straight, level, bare wire: no
  inverted-V, sag, or insulation.
- **Between-sample peaks.** In Whole Band mode, three samples per band
  can miss an SWR peak between them on the wide bands (80m, 10m, 6m).
- **Your exact frequencies.** The CW / digital and phone frequencies are
  typical US operating spots; if you work elsewhere in a band, Whole Band
  is the safer check.
