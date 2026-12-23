<!-- PORTFOLIO_VISUAL_START -->
<p align="center">
  <img src="assets/portfolio-header.gif" width="960" alt="mHz QPO Search · Explore energy-resolved millihertz signals with Lomb–Scargle periodograms.">
</p>
<!-- PORTFOLIO_VISUAL_END -->

# mHz QPO Search

[mHz QPO Search cover](assets/banner.svg)

[![Quality checks](https://github.com/varunastronomy/mhz-qpo-search/actions/workflows/quality-checks.yml/badge.svg)](https://github.com/varunastronomy/mhz-qpo-search/actions/workflows/quality-checks.yml)

Lomb–Scargle and energy-resolved searches for candidate millihertz quasi-periodic oscillations.

> **Scientific boundary:** Candidate peaks require red-noise, window-function, GTI, and search-trials assessment; the archived script writes a log by design.

## Copyright, permission, and mandatory citation

> **COPYRIGHT © 2026 M. VARUN, CHRIST (DEEMED TO BE UNIVERSITY), BENGALURU, INDIA. ALL RIGHTS RESERVED.**
>
> **NO PERMISSION IS GRANTED TO USE, COPY, MODIFY, REDISTRIBUTE, REPUBLISH, OR INCORPORATE THIS SOFTWARE INTO ANOTHER PROJECT WITHOUT PRIOR WRITTEN PERMISSION FROM THE AUTHOR. APPROVED USE REQUIRES CLEAR ATTRIBUTION AND CITATION.**

## Installation and use

```bash
python -m pip install -r requirements.txt
python mhz_qpo_search.py --help
```

Some interactive scripts do not implement `--help`; run them from a prepared analysis directory and follow their prompts. Read the source-level defaults before execution. Mission-specific programs additionally require the relevant mission software, calibration, network access, and data layout.

## Provenance and validation

The scientific source is copied from `master_QPO.py` in the private research archive. The archived original remains unchanged. Repository checks validate Python syntax only. No real observation, mission pipeline, fit, download, plot suite, or scientific result was executed or validated for publication. Outputs must be inspected before scientific use.

No open-source license is granted. Citation metadata are in [`CITATION.cff`](CITATION.cff).

## Author

**M. Varun**<br>X-ray astronomy researcher and scientific Python developer<br>CHRIST (Deemed to be University), Bengaluru, India<br>[GitHub: varunastronomy](https://github.com/varunastronomy)
