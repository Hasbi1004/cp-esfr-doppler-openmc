"""
rerun_pd125.py
==============
Run ulang P/D 1,25 pada 2000 K dan 2500 K dengan seed BARU, untuk mengecek
apakah K_D lokal 2000-2500 K (-1005 +/- 40 pcm) hanya fluktuasi statistik.

AMAN untuk hasil lain:
  - hasil disimpan di folder baru "rerun_PD125/", BUKAN di "hasil/"
  - ringkasan.csv, doppler.csv, dan 30 run lama TIDAK disentuh
  - model, material, dan pengaturan sama persis dengan model_mox3600.py
    (fungsi diambil langsung dari file itu), hanya seed yang berbeda

Cara pakai (folder yang sama dengan model_mox3600.py):
  python rerun_pd125.py
"""
import csv
import math
from pathlib import Path

import model_mox3600 as m

PD = 1.25
FOLDER = Path("rerun_PD125")
# Seed baru, berbeda dari semua seed 30 run lama (20261229-20261634)
RUN_BARU = [(2000.0, 20269901), (2500.0, 20269902)]

# Hasil lama dari tabel_rho.csv (pcm), untuk pembanding
RHO_LAMA = {1500.15: (11307, 7), 2000.0: (11040, 6), 2500.0: (10815, 6)}


def kd_lokal(r1, s1, r2, s2, t1, t2):
    ln = math.log(t2 / t1)
    return (r2 - r1) / ln, math.hypot(s1, s2) / ln


def main():
    FOLDER.mkdir(exist_ok=True)
    baru = {}
    for t, seed in RUN_BARU:
        print(f"Run P/D {PD}, T = {t} K, seed = {seed}")
        k, sk = m.jalankan_satu(t, PD, seed, FOLDER / f"T{t:.0f}")
        r, sr = m.rho_pcm(k, sk)
        baru[t] = (r, sr)
        print(f"   k_inf = {k:.5f} +/- {sk:.5f}   rho = {r:.0f} +/- {sr:.0f} pcm")

    # Bandingkan rho lama dan baru
    print("\nPerbandingan rho (pcm):")
    for t in (2000.0, 2500.0):
        (rl, sl), (rb, sb) = RHO_LAMA[t], baru[t]
        z = (rb - rl) / math.hypot(sl, sb)
        print(f"  {t:.0f} K: lama {rl} +/- {sl}, baru {rb:.0f} +/- {sb:.0f}, "
              f"selisih {rb - rl:+.0f} pcm ({z:+.1f} sigma)")

    # K_D lokal dengan rho baru (rho 1500,15 K tetap dari run lama)
    r15, s15 = RHO_LAMA[1500.15]
    print("\nK_D lokal P/D 1,25 (pcm):")
    for label, sumber in (("lama", RHO_LAMA), ("baru", baru)):
        r20, s20 = sumber[2000.0]
        r25, s25 = sumber[2500.0]
        a = kd_lokal(r15, s15, r20, s20, 1500.15, 2000.0)
        b = kd_lokal(r20, s20, r25, s25, 2000.0, 2500.0)
        print(f"  {label}: 1500,15-2000 K = {a[0]:.0f} +/- {a[1]:.0f}   "
              f"2000-2500 K = {b[0]:.0f} +/- {b[1]:.0f}")
    print("  (pembanding P/D 1,21 pada 2000-2500 K: -836 +/- 39)")

    with open(FOLDER / "hasil_rerun.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["PD", "T_fuel_K", "seed", "rho_pcm", "sigma_rho_pcm"])
        for t, seed in RUN_BARU:
            w.writerow([PD, t, seed, round(baru[t][0], 1), round(baru[t][1], 1)])
    print(f"\nTersimpan di {FOLDER / 'hasil_rerun.csv'}")


if __name__ == "__main__":
    main()
