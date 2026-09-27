#!usr/bin/python
import numpy as np
import matplotlib.pyplot as plt
import warnings
import os
import sys
import glob
import readline
from operator import itemgetter

from astropy.timeseries import LombScargle
from stingray import EventList, Lightcurve, LombScarglePowerspectrum

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=UserWarning)

# ==================================================
# TAB COMPLETION
# ==================================================
def completer(text, state):
    options = [f for f in glob.glob(text + '*') if os.path.isfile(f)]
    if state < len(options):
        return options[state]
    return None

readline.set_completer(completer)
readline.parse_and_bind("tab: complete")

# ==================================================
# USER INPUT
# ==================================================
print("\n" + "=" * 80)
print("NICER mHz QPO ANALYSIS PIPELINE")
print("=" * 80)
print("Tip: Press TAB to autocomplete filenames\n")

evt_file = input("Enter NICER event file: ").strip()
if not os.path.exists(evt_file):
    print(f"ERROR: File '{evt_file}' not found.")
    sys.exit(1)

evt_tag = os.path.splitext(os.path.basename(evt_file))[0]

log_file = f"{evt_tag}_analysis_log.txt"
log_fh = open(log_file, "w")

def logprint(*args):
    print(*args)
    print(*args, file=log_fh)
    log_fh.flush()

# ==================================================
# ENERGY MODE SELECTION
# ==================================================
print("\nENERGY SELECTION MODE")
print("-" * 40)
print("y : Use FIXED energy band (e.g. 2-10 or 0.5-3.2)")
print("n : FULL detailed energy search")
energy_mode = input("Enter choice (y/n): ").strip().lower()

fixed_energy_band = None
if energy_mode == "y":
    band_str = input("Enter energy range (emin-emax): ").strip()
    try:
        emin_user, emax_user = map(float, band_str.split("-"))
        if emin_user <= 0 or emax_user <= emin_user:
            raise ValueError
        fixed_energy_band = (emin_user, emax_user)
        logprint(f"ENERGY MODE : FIXED ({emin_user:.2f}-{emax_user:.2f} keV)")
    except Exception:
        print("ERROR: Invalid energy range.")
        sys.exit(1)
elif energy_mode == "n":
    logprint("ENERGY MODE : FULL DETAILED SEARCH")
else:
    print("ERROR: Enter y or n.")
    sys.exit(1)

# ==================================================
# LOAD EVENTS & GTIs
# ==================================================
evt = EventList.read(evt_file, format="fits")
segments = evt.split_by_gti()

min_gti_length = 500.0
valid_segments = [
    seg for seg in segments
    if (seg.gti[0][1] - seg.gti[0][0]) >= min_gti_length
]

logprint("\n" + "=" * 80)
logprint("DATA SUMMARY")
logprint("=" * 80)
logprint(f"Event file        : {evt_file}")
logprint(f"Total events      : {len(evt.time)}")
logprint(f"GTIs selected     : {len(valid_segments)} (>= {min_gti_length:.0f} s)")

# ==================================================
# FULL LIGHT CURVE
# ==================================================
full_lc = Lightcurve.make_lightcurve(evt.time, dt=1.0)
full_lc.apply_gtis(inplace=True)

plt.figure(figsize=(10, 4), dpi=300)
plt.plot(full_lc.time - full_lc.time[0], full_lc.counts,
         color="gray", alpha=0.4)

colors = plt.cm.tab10(np.linspace(0, 1, len(valid_segments)))
for i, (seg, c) in enumerate(zip(valid_segments, colors), start=1):
    lc_seg = Lightcurve.make_lightcurve(seg.time, dt=1.0)
    plt.plot(lc_seg.time - full_lc.time[0], lc_seg.counts,
             color=c, lw=1.5, label=f"Seg {i}")

plt.xlabel("Time (s)", fontsize=14)
plt.ylabel("Counts / s", fontsize=14)
plt.title("NICER Light Curve with GTI Segments", fontsize=16)
plt.tick_params(direction="in", top=True, right=True, labelsize=13)
plt.legend(fontsize=9, ncol=2)
plt.tight_layout()
plt.show()

# ==================================================
# FREQUENCY SETUP
# ==================================================
fmin_full, fmax_full = 0.002, 0.02
fmin_phys, fmax_phys = 0.005, 0.009
freq_full = np.linspace(fmin_full, fmax_full, 5000)

# ==================================================
# ENERGY SEARCH GRID (AUTO MODE)
# ==================================================
emin_coarse = np.arange(0.3, 9.6, 0.2)
emax_coarse = np.arange(1.0, 12.1, 0.2)
fine_step = 0.02
fine_radius = 0.4
min_width, max_width = 0.3, 8.0
top_k_candidates = 12

# ==================================================
# CONTAINERS
# ==================================================
results = []
plot_cache = []

# ==================================================
# MAIN LOOP
# ==================================================
for sidx, seg in enumerate(valid_segments, start=1):

    best_band = None
    best_band_info = None
    best_peak_power = -np.inf

    # --------------------------------------------------
    # FIXED ENERGY MODE
    # --------------------------------------------------
    if fixed_energy_band is not None:
        emin, emax = fixed_energy_band
        seg_evt = seg.apply_mask(
            (seg.energy >= emin) & (seg.energy <= emax),
            inplace=False
        )
        if len(seg_evt.time) < 200:
            continue

        lc = Lightcurve.make_lightcurve(seg_evt.time, dt=1.0)
        counts = lc.counts - np.mean(lc.counts)

        ls = LombScargle(lc.time, counts, normalization="psd")
        mask = (freq_full >= fmin_phys) & (freq_full <= fmax_phys)
        power = ls.power(freq_full[mask])

        idx = np.argmax(power)
        best_peak_power = power[idx]
        best_band = fixed_energy_band
        best_band_info = {
            "seg_evt": seg_evt,
            "lc": lc,
            "peak_freq": freq_full[mask][idx]
        }

    # --------------------------------------------------
    # FULL DETAILED SEARCH MODE
    # --------------------------------------------------
    else:
        coarse_candidates = []

        for emin in emin_coarse:
            for emax in emax_coarse:
                if emax <= emin:
                    continue
                width = emax - emin
                if width < min_width or width > max_width:
                    continue

                seg_evt = seg.apply_mask(
                    (seg.energy >= emin) & (seg.energy <= emax),
                    inplace=False
                )
                if len(seg_evt.time) < 200:
                    continue

                lc = Lightcurve.make_lightcurve(seg_evt.time, dt=1.0)
                counts = lc.counts - np.mean(lc.counts)
                if np.all(counts == 0):
                    continue

                ls = LombScargle(lc.time, counts, normalization="psd")
                mask = (freq_full >= fmin_phys) & (freq_full <= fmax_phys)
                power = ls.power(freq_full[mask])

                idx = np.argmax(power)
                coarse_candidates.append(
                    (power[idx], freq_full[mask][idx], emin, emax)
                )

        if not coarse_candidates:
            continue

        coarse_candidates.sort(key=itemgetter(0), reverse=True)
        top_candidates = coarse_candidates[:top_k_candidates]

        for _, _, c_emin, c_emax in top_candidates:
            emin_fine = np.arange(c_emin - fine_radius, c_emin + fine_radius, fine_step)
            emax_fine = np.arange(c_emax - fine_radius, c_emax + fine_radius, fine_step)

            for emin in emin_fine:
                for emax in emax_fine:
                    if emax <= emin:
                        continue
                    width = emax - emin
                    if width < min_width or width > max_width:
                        continue

                    seg_evt = seg.apply_mask(
                        (seg.energy >= emin) & (seg.energy <= emax),
                        inplace=False
                    )
                    if len(seg_evt.time) < 200:
                        continue

                    lc = Lightcurve.make_lightcurve(seg_evt.time, dt=1.0)
                    counts = lc.counts - np.mean(lc.counts)
                    if np.all(counts == 0):
                        continue

                    ls = LombScargle(lc.time, counts, normalization="psd")
                    mask = (freq_full >= fmin_phys) & (freq_full <= fmax_phys)
                    power = ls.power(freq_full[mask])

                    idx = np.argmax(power)
                    if power[idx] > best_peak_power:
                        best_peak_power = power[idx]
                        best_band = (emin, emax)
                        best_band_info = {
                            "seg_evt": seg_evt,
                            "lc": lc,
                            "peak_freq": freq_full[mask][idx]
                        }

    if best_band_info is None:
        continue

    # ==================================================
    # FINAL ASTROPY + STINGRAY PDS
    # ==================================================
    best_lc = best_band_info["lc"]
    best_seg_evt = best_band_info["seg_evt"]

    counts = best_lc.counts - np.mean(best_lc.counts)
    ls_ast = LombScargle(best_lc.time, counts, normalization="psd")
    power_ast = ls_ast.power(freq_full)
    best_freq_ast = freq_full[np.argmax(power_ast)]

    Tseg = best_seg_evt.time.max() - best_seg_evt.time.min()
    df = 1.0 / (10.0 * Tseg)

    ls_st = LombScarglePowerspectrum(
        best_seg_evt,
        dt=1.0,
        min_freq=fmin_full,
        max_freq=fmax_full,
        df=df,
        norm="leahy"
    )

    freq_st = ls_st.freq[1:]
    power_st = ls_st.power[1:].real
    best_freq_st = freq_st[np.argmax(power_st)]
    best_pow_st = np.max(power_st)

    FAP_4sigma = 3.2e-5
    z4 = -np.log(1 - (1 - FAP_4sigma)**(1 / len(freq_st)))

    results.append([
        sidx,
        f"{Tseg:.1f}",
        f"{best_band[0]:.2f}-{best_band[1]:.2f}",
        f"{best_freq_ast*1e3:.2f}",
        f"{np.max(power_ast):.3e}",
        f"{best_freq_st*1e3:.2f}",
        f"{best_pow_st:.2f}",
        f"{z4:.2f}"
    ])

    plot_cache.append({
        "segment": sidx,
        "band": best_band,
        "freq_ast": freq_full,
        "pow_ast": power_ast,
        "f_ast": best_freq_ast,
        "freq_st": freq_st,
        "pow_st": power_st,
        "f_st": best_freq_st,
        "z4": z4
    })

# ==================================================
# FINAL TABLE
# ==================================================
logprint("\n" + "=" * 150)
logprint(
    f"{'Seg':<5} | {'Time(s)':<8} | {'Energy (keV)':<18} | "
    f"{'Astropy f (mHz)':<15} | {'Astropy Power':<15} | "
    f"{'Stingray f (mHz)':<17} | {'Stingray Power':<15} | {'4σ Thr':<8}"
)
logprint("-" * 150)
for row in results:
    logprint(
        f"{row[0]:<5} | {row[1]:<8} | {row[2]:<18} | "
        f"{row[3]:<15} | {row[4]:<15} | "
        f"{row[5]:<17} | {row[6]:<15} | {row[7]:<8}"
    )
logprint("=" * 150)
log_fh.close()

# ==================================================
# INTERACTIVE PLOTTING
# ==================================================
def on_key(event, fig, band, segnum):
    if event.key == 's':
        emin, emax = band
        fname = f"Best_plot_{evt_tag}_Seg{segnum}_{emin:.2f}-{emax:.2f}keV.png"
        fig.savefig(fname, dpi=300, bbox_inches="tight")
        print(f"Saved: {fname}")
        plt.close(fig)
    elif event.key == 'q':
        plt.close(fig)

for data in plot_cache:
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), sharex=True)
    for ax in axes:
        ax.tick_params(direction='in', top=True, right=True,
                       labelsize=14, length=6, width=1.5)

    axes[0].plot(data["freq_ast"] * 1e3, data["pow_ast"], lw=2.5,
                 label=f"Peak = {data['f_ast']*1e3:.2f} mHz")
    axes[0].axvline(data["f_ast"] * 1e3, color="black", ls="--")
    axes[0].set_title("Astropy Lomb–Scargle (PSD)", fontsize=16)
    axes[0].set_xlabel("Frequency (mHz)", fontsize=14)
    axes[0].set_ylabel("Power", fontsize=14)
    axes[0].legend(fontsize=13, frameon=False)

    axes[1].plot(data["freq_st"] * 1e3, data["pow_st"], color="red", lw=2.2,
                 label=f"Peak = {data['f_st']*1e3:.2f} mHz")
    axes[1].axvline(data["f_st"] * 1e3, color="black", ls="--")
    axes[1].axhline(data["z4"], color="black", ls=":", lw=2)
    axes[1].text(0.98, data["z4"] * 1.02, "4σ significance",
                 ha="right", va="bottom", fontsize=13,
                 transform=axes[1].get_yaxis_transform())
    axes[1].set_title("Stingray Lomb–Scargle (Leahy)", fontsize=16)
    axes[1].set_xlabel("Frequency (mHz)", fontsize=14)
    axes[1].set_ylabel("Power", fontsize=14)
    axes[1].legend(fontsize=13, frameon=False)

    fig.suptitle(
        f"Segment {data['segment']} | Best band: {data['band'][0]:.2f}–{data['band'][1]:.2f} keV",
        fontsize=14
    )

    fig.canvas.mpl_connect(
        'key_press_event',
        lambda event, fig=fig, band=data["band"], seg=data["segment"]:
            on_key(event, fig, band, seg)
    )

    plt.tight_layout()
    plt.show()
