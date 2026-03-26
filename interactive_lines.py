import matplotlib
matplotlib.use('TkAgg')  

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.io import fits

# ================================
# USER INPUT
# ================================
teff_bins = [4250, 4350, 4450, 4550, 4650, 4750, 4850, 4950, 5050, 5150]
logg_bin = 4.6
feh_bin = -0.10
arm = 1  # blue arm

# ================================
# Fe/H string formatting
# ================================
feh_str = f"m{min(abs(int(feh_bin*100)),999):03}" if feh_bin < 0 else f"p{min(int(feh_bin*100),999):03}"

# ================================
# PATHS
# ================================
base = "/Users/amondal/Downloads/PhD/STACKED_SPECTRA_10MAR26"
linelist_path = "/Users/amondal/Downloads/PhD/LINELIST/EPIC_linelist_sorted.txt"

# ================================
# Load linelist
# ================================
linelist = pd.read_csv(
    linelist_path,
    delim_whitespace=True,
    comment="#",
    names=["Element", "Ion", "Wavelength"]
)
# ================================
# FUNCTIONS
# ================================
def refractive_index_Edlen1966(wl_vac):
    sigsq = 1.e8/np.square(wl_vac)  # wl in Angstroms
    return 1 + 1.e-8 * ( 8342.13 + 2406030/(130 - sigsq) + 15997/(38.9 - sigsq) )

def vac2air_Edlen1966(wl_vac, tol=1.e-10, niter=20):
    wl_air = np.zeros_like(wl_vac)
    for i in range(len(wl_vac)):
        it = 0
        air, air_old = wl_vac[i], 0.0
        while it < niter and abs(air - air_old)/air > tol:
            air_old = air
            air = wl_vac[i] / refractive_index_Edlen1966(air_old)
            it += 1
        wl_air[i] = air
    return wl_air
linelist["Wavelength_air"] = vac2air_Edlen1966(linelist["Wavelength"].values)

# ================================
# CLICK FUNCTION
# ================================
marked_points = []  # store all annotations

def on_click(event, spectra):
    global marked_points

    if event.xdata is None:
        return

    ax = plt.gca()

    # ============================
    # LEFT CLICK → DELETE
    # ============================
    if event.button == 1:  # left click

        if not marked_points:
            return

        # find nearest marked point
        distances = [abs(mp["x"] - event.xdata) for mp in marked_points]
        idx = np.argmin(distances)

        nearest = marked_points.pop(idx)

        # remove ALL associated artists
        nearest["point"].remove()
        nearest["line"].remove()
        nearest["text"].remove()

        plt.draw()
        print("Deleted a line")
        return

    # ============================
    # RIGHT CLICK → ADD
    # ============================
    if event.button == 3:  # right click

        x_click = event.xdata

        best_spec = None
        best_idx = None
        min_dist = np.inf

        for wave, flux, T in spectra:
            idx = np.argmin(np.abs(wave - x_click))
            dist = abs(wave[idx] - x_click)

            if dist < min_dist:
                min_dist = dist
                best_spec = (wave, flux, T)
                best_idx = idx

        if best_spec is None:
            return

        wave, flux, T = best_spec
        idx = best_idx

        if idx <= 0 or idx >= len(wave) - 1:
            return

        # 3-point parabola fit
        x_fit = wave[idx-1:idx+2]
        y_fit = flux[idx-1:idx+2]

        a, b, c = np.polyfit(x_fit, y_fit, 2)

        x_min = -b / (2 * a)
        y_min = a*x_min**2 + b*x_min + c

        print("\n==============================")
        print(f"T = {T} K")
        print(f"Minimum wavelength: {x_min:.4f} Å")
        print(f"Flux at minimum:    {y_min:.4f}")
        print("==============================")

        # parabola curve
        x_dense = np.linspace(x_fit[0], x_fit[-1], 100)
        y_dense = a*x_dense**2 + b*x_dense + c

        line, = ax.plot(x_dense, y_dense, "r--", lw=1.5)
        point = ax.scatter(x_min, y_min, color="red", zorder=5)

        txt = ax.text(
            x_min,
            y_min - 0.05,
            f"{x_min:.2f} Å\nT={T}",
            fontsize=9,
            ha="center",
            va="top",
            color="red",
            bbox=dict(facecolor="white", alpha=0.7, edgecolor="none")
        )

        # store everything so we can delete later
        marked_points.append({
            "x": x_min,
            "point": point,
            "line": line,
            "text": txt
        })

        plt.draw()

# ================================
# BLUE ARM RANGE
# ================================
blue_min, blue_max = 4710.42, 4905.00
window_size = 10

# ================================
# MAIN LOOP
# ================================
for window_start in np.arange(blue_min, blue_max, window_size):

    window_end = window_start + window_size

    fig, ax = plt.subplots(figsize=(10, 5))

    colors = plt.cm.BuPu(np.linspace(0.2, 0.8, len(teff_bins)))

    spectra_in_window = []

    # ============================
    # LOAD + PLOT SPECTRA
    # ============================
    for i, T in enumerate(teff_bins):

        gfolder = f"g{int(round(logg_bin * 10))}"
        filename = f"T{int(T)}g{int(round(logg_bin * 10))}{feh_str}_{arm}.fits"
        stacked_path = os.path.join(base, f"T{int(T)}", gfolder, filename)

        if not os.path.exists(stacked_path):
            continue

        with fits.open(stacked_path) as hdul:
            wave = hdul[1].data["wavelength"]
            flux = hdul[1].data["flux"]

        finite = np.isfinite(flux)
        wave = wave[finite]
        flux = flux[finite]

        mask = (wave >= window_start) & (wave <= window_end)
        wave_win = wave[mask]
        flux_win = flux[mask]

        if len(wave_win) < 3:
            continue

        spectra_in_window.append((wave_win, flux_win, T))

        ax.plot(wave_win, flux_win, color=colors[i], lw=0.8, label=f"T={T} K")

    # ============================
    # LINELIST
    # ============================
    ax.axhline(1.0, color="gray", linestyle="--", lw=1.0, alpha=0.7)

    for _, row in linelist.iterrows():
        wl = row["Wavelength_air"]

        if window_start <= wl <= window_end:
            ax.axvline(wl, color="black", linestyle="--", alpha=0.5)
            ax.text(
                wl,
                1.05,
                f"{row['Element']} {row['Ion']}",
                rotation=90,
                fontsize=8,
                ha="right",
                va="bottom",
                color="darkred",
            )

    # ============================
    # FORMATTING
    # ============================
    ax.set_xlim(window_start, window_end)
    ax.set_ylim(0, 1.2)
    ax.set_xlabel("Wavelength (Å)", weight="bold")
    ax.set_ylabel("Flux", weight="bold")
    ax.set_title(f"Blue Arm: {window_start:.1f}–{window_end:.1f} Å", weight="bold")
    ax.legend(fontsize=8, loc="lower left")

    plt.tight_layout()

    # ============================
    # CLICK EVENT CONNECT
    # ============================
    fig.canvas.mpl_connect(
        "button_press_event",
        lambda event, spectra=spectra_in_window: on_click(event, spectra)
    )

    plt.show()