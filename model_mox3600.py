"""
Model pin-cell heksagonal teras CP-ESFR oksida (MOX-3600)
Sumber:
  [NEA] OECD/NEA, NEA/NSC/R(2015)9, teras MOX-3600
        Tabel 2.1 (temperatur), 2.4 (geometri), 2.5 (fraksi volume),
        2.11 (bahan bakar zona dalam, BOC), 2.13 (struktur & pendingin)
  [NIK] Nikitin, Fridman, Mikityuk, Tabel 1 (jari-jari lubang tengah pelet)"""


import argparse
import csv
import math
from pathlib import Path

import numpy as np
import openmc

# ======================================================================
# 1. MASUKAN 
# ======================================================================
# --- Temperatur [NEA] Tabel 2.1 ---
T_FUEL_NOM = 1227.0 + 273.15   # K, temperatur rata-rata bahan bakar oksida
T_STRUKTUR = 470.0 + 273.15    # K, kelongsong ODS, EM10, dan natrium (tetap)

# --- Geometri [NEA] Tabel 2.4, [NIK] Tabel 1 (cm) ---
P_SA = 21.2205      # pitch perangkat
FF_OUT = 20.7468    # flat-to-flat luar duct
T_DUCT = 0.4525     # tebal dinding duct EM10
N_PIN = 271
R_CO = 0.5419       # jari-jari luar kelongsong (termasuk kawat spasi)
R_CI = 0.4893       # jari-jari dalam kelongsong
R_F = 0.4742        # jari-jari luar pelet
R_H = 0.1257        # jari-jari lubang tengah pelet [NIK]
TINGGI = 100.0      # tinggi model aksial (bidang reflektif -> tak hingga aksial)

# --- Besaran turunan (sheet Geometri baris 16-23) ---
FF_IN = FF_OUT - 2 * T_DUCT
A_SA = math.sqrt(3) / 2 * P_SA**2
A_DUCT = math.sqrt(3) / 2 * (FF_OUT**2 - FF_IN**2)
A_SEL_NOM = A_SA / N_PIN
P_EKV = math.sqrt(A_SEL_NOM / (math.sqrt(3) / 2))     # = P_SA / sqrt(N_PIN)
D_PIN = 2 * R_CO
PD_NOM = P_EKV / D_PIN                                # ~1,1894
A_EM10 = A_DUCT / N_PIN                               # dijaga tetap saat P/D berubah

# --- Variasi (sheet Variasi PD dan Variasi Temperatur) ---
PD_LIST = [1.12, 1.15, PD_NOM, 1.21, 1.25]
T_LIST = [600.0, 900.0, 1200.0, T_FUEL_NOM, 2000.0, 2500.0]

# --- Bahan bakar zona dalam, BOC, lapisan 40,22-60,33 cm [NEA] Tabel 2.11
#     atom/(barn.cm). Kunci huruf saja = unsur alami (add_element).
FUEL = {
    "O": 4.2825e-02,
    "U234": 1.6555e-06, "U235": 2.9137e-05, "U236": 4.7679e-06, "U238": 1.8322e-02,
    "Np237": 5.5220e-06, "Np239": 4.8411e-06,
    "Pu238": 8.6992e-05, "Pu239": 1.8845e-03, "Pu240": 1.0108e-03,
    "Pu241": 2.0474e-04, "Pu242": 3.1762e-04,
    "Am241": 3.6419e-05, "Am242": 1.5317e-08, "Am242_m1": 1.3853e-06, "Am243": 2.9501e-05,
    "Cm242": 2.7086e-06, "Cm243": 1.4828e-07, "Cm244": 5.1600e-06,
    "Cm245": 2.9876e-07, "Cm246": 9.5184e-09,
    "Mo": 2.7413e-03,
}
# --- Struktur dan pendingin [NEA] Tabel 2.13, atom/(barn.cm) ---
ODS = {
    "C": 3.5740e-04, "O": 3.9924e-04, "Ti": 5.3824e-04, "Cr": 1.7753e-02,
    "Fe": 5.3872e-02, "Ni": 3.6588e-04, "Mn": 2.3441e-04, "P": 2.7718e-05,
    "Al": 9.1482e-03, "Co": 2.1852e-04, "Cu": 1.0135e-04, "Y": 2.6616e-04,
}
EM10 = {
    "C": 3.8254e-04, "Si": 4.9089e-04, "Ti": 1.9203e-05, "Cr": 7.5122e-03,
    "Fe": 7.3230e-02, "Ni": 3.9162e-04, "Mo": 4.7925e-04, "Mn": 4.1817e-04,
}
NA = {"Na": 2.1924e-02}

# --- Pengaturan simulasi ---
PARTICLES = 100_000     # partikel per siklus
INACTIVE = 100          # siklus tidak aktif (dibuang)
BATCHES = 600           # total siklus (aktif = BATCHES - INACTIVE)
SEED_DASAR = 20261128   # seed tiap run unik per kombinasi (P/D, T)
FOLDER_HASIL = Path("hasil")


# ======================================================================
# 2. GEOMETRI SEL UNTUK SATU P/D
# ======================================================================
def luas_sel(pd):
    """Luas sel heksagonal (cm2) untuk P/D tertentu, A = (sqrt3/2) p^2."""
    p = pd * D_PIN
    return math.sqrt(3) / 2 * p**2


def fraksi_volume(pd):
    """Fraksi volume tiap daerah pada P/D tertentu """
    a = luas_sel(pd)
    a_na = a - math.pi * R_CO**2 - A_EM10
    return {
        "bahan bakar": math.pi * (R_F**2 - R_H**2) / a,
        "kelongsong ODS": math.pi * (R_CO**2 - R_CI**2) / a,
        "EM10": A_EM10 / a,
        "natrium": a_na / a,
        "hampa (celah + lubang)": math.pi * (R_CI**2 - R_F**2 + R_H**2) / a,
    }


def _material(nama, densitas, temperatur):
    m = openmc.Material(name=nama)
    m.set_density("sum")          # nilai add_nuclide/add_element = atom/(barn.cm)
    for kunci, n in densitas.items():
        if kunci.isalpha():
            m.add_element(kunci, n)
        else:
            m.add_nuclide(kunci, n)
    m.temperature = temperatur
    return m


def campuran_luar(pd):
    """Densitas Na + EM10 yang dihomogenkan di luar kelongsong.
    Luas EM10 per pin tetap; sisa luas di luar kelongsong diisi natrium."""
    a_luar = luas_sel(pd) - math.pi * R_CO**2
    a_na = a_luar - A_EM10
    if a_na <= 0:
        raise ValueError(f"P/D = {pd} terlalu kecil: tidak ada ruang untuk natrium")
    w_na, w_em = a_na / a_luar, A_EM10 / a_luar
    dens = {}
    for unsur, n in NA.items():
        dens[unsur] = dens.get(unsur, 0.0) + n * w_na
    for unsur, n in EM10.items():
        dens[unsur] = dens.get(unsur, 0.0) + n * w_em
    return dens, w_na, w_em


# ======================================================================
# 3. MODEL OPENMC
# ======================================================================
def buat_model(t_fuel, pd, seed, particles=PARTICLES, inactive=INACTIVE,
               batches=BATCHES):
    p = pd * D_PIN

    # --- Material ---
    fuel = _material("MOX", FUEL, t_fuel)
    clad = _material("ODS", ODS, T_STRUKTUR)
    dens_luar, _, _ = campuran_luar(pd)
    luar = _material("Na + EM10", dens_luar, T_STRUKTUR)
    materials = openmc.Materials([fuel, clad, luar])

    # --- Permukaan ---
    s_h = openmc.ZCylinder(r=R_H)
    s_f = openmc.ZCylinder(r=R_F)
    s_ci = openmc.ZCylinder(r=R_CI)
    s_co = openmc.ZCylinder(r=R_CO)
    hexa = openmc.model.HexagonalPrism(edge_length=p / math.sqrt(3),
                                       orientation="y",
                                       boundary_type="reflective")
    z_bawah = openmc.ZPlane(z0=-TINGGI / 2, boundary_type="reflective")
    z_atas = openmc.ZPlane(z0=TINGGI / 2, boundary_type="reflective")
    aksial = +z_bawah & -z_atas

    # --- Sel (lubang dan celah = hampa, tanpa material) ---
    c_lubang = openmc.Cell(name="lubang tengah", region=-s_h & aksial)
    c_fuel = openmc.Cell(name="bahan bakar", fill=fuel, region=+s_h & -s_f & aksial)
    c_celah = openmc.Cell(name="celah", region=+s_f & -s_ci & aksial)
    c_clad = openmc.Cell(name="kelongsong", fill=clad, region=+s_ci & -s_co & aksial)
    c_luar = openmc.Cell(name="Na + EM10", fill=luar, region=+s_co & -hexa & aksial)
    geometry = openmc.Geometry([c_lubang, c_fuel, c_celah, c_clad, c_luar])

    # --- Pengaturan ---
    s = openmc.Settings()
    s.run_mode = "eigenvalue"
    s.particles = particles
    s.inactive = inactive
    s.batches = batches
    s.seed = seed
    # Interpolasi antar-temperatur tabulasi + windowed multipole di daerah
    # resonansi terselesaikan (pelebaran Doppler tepat di temperatur run)
    s.temperature = {"method": "interpolation", "multipole": True}

    ll = (-p / 2, -p / math.sqrt(3), -TINGGI / 2)
    ur = (p / 2, p / math.sqrt(3), TINGGI / 2)
    kotak = openmc.stats.Box((-R_F, -R_F, -TINGGI / 2), (R_F, R_F, TINGGI / 2))
    try:   # OpenMC >= 0.15
        s.source = openmc.IndependentSource(space=kotak,
                                            constraints={"fissionable": True})
    except TypeError:   # OpenMC 0.13-0.14
        kotak.only_fissionable = True
        s.source = openmc.IndependentSource(space=kotak)

    # Mesh entropi Shannon (cek konvergensi sumber fisi, III.3.3)
    mesh_ent = openmc.RegularMesh()
    mesh_ent.lower_left, mesh_ent.upper_right = ll, ur
    mesh_ent.dimension = (4, 4, 20)
    s.entropy_mesh = mesh_ent

    # --- Tally spektrum neutron di bahan bakar (III.4.3) ---
    grup = openmc.mgxs.GROUP_STRUCTURES["ECCO-1968"]
    t_spek = openmc.Tally(name="spektrum")
    t_spek.filters = [openmc.CellFilter([c_fuel]), openmc.EnergyFilter(grup)]
    t_spek.scores = ["flux"]
    tallies = openmc.Tallies([t_spek])

    return openmc.Model(geometry, materials, s, tallies)


# ======================================================================
# 4. MENJALANKAN DAN MEMBACA HASIL
# ======================================================================
def rho_pcm(k, sk):
    """rho = (k-1)/k x 1e5 pcm; sigma_rho = sigma_k / k^2 x 1e5 (Bab IV)."""
    return (k - 1) / k * 1e5, sk / k**2 * 1e5


def _nama_run(pd, t):
    return f"PD{pd:.4f}_T{t:.2f}"


def jalankan_satu(t_fuel, pd, seed, folder, threads=None, **kw):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    model = buat_model(t_fuel, pd, seed, **kw)
    sp_path = model.run(cwd=folder, threads=threads)
    with openmc.StatePoint(sp_path) as sp:
        k = sp.keff
        entropi = np.array(sp.entropy)
        tal = sp.get_tally(name="spektrum")
        phi = tal.mean.ravel()
        sphi = tal.std_dev.ravel()
        e = tal.find_filter(openmc.EnergyFilter).values
    # spektrum per letargi
    du = np.log(e[1:] / e[:-1])
    with open(folder / "spektrum.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["E_bawah_eV", "E_atas_eV", "fluks", "sigma_fluks", "fluks_per_letargi"])
        for i in range(len(phi)):
            w.writerow([e[i], e[i + 1], phi[i], sphi[i], phi[i] / du[i]])
    np.savetxt(folder / "entropi.txt", entropi)
    return k.nominal_value, k.std_dev


def jalankan_semua(pd_list=PD_LIST, t_list=T_LIST, threads=None, **kw):
    FOLDER_HASIL.mkdir(exist_ok=True)
    ringkasan = FOLDER_HASIL / "ringkasan.csv"
    sudah = set()
    if ringkasan.exists():
        with open(ringkasan) as f:
            baris = list(csv.DictReader(f))
        sudah = {r["run"] for r in baris}
        seed_terpakai = {int(r["seed"]) for r in baris}
    else:
        seed_terpakai = set()
        with open(ringkasan, "w", newline="") as f:
            csv.writer(f).writerow(["run", "PD", "T_fuel_K", "seed", "k_inf",
                                    "sigma_k", "rho_pcm", "sigma_rho_pcm"])
    nomor = 0
    for pd in pd_list:
        for t in t_list:
            i_pd = min(range(len(PD_LIST)), key=lambda i: abs(PD_LIST[i] - pd))
            i_t = min(range(len(T_LIST)), key=lambda i: abs(T_LIST[i] - t))
            nomor += 1
            nama = _nama_run(pd, t)
            if nama in sudah:
                print(f"[{nomor}] {nama} sudah ada, dilewati")
                continue
            # seed unik per kombinasi (P/D, T) dan tidak pernah sama dengan seed run sebelumnya
            seed = SEED_DASAR + 100 * (i_pd + 1) + (i_t + 1)
            while seed in seed_terpakai:
                seed += 1000
            seed_terpakai.add(seed)
            print(f"[{nomor}] {nama}  seed={seed}")
            k, sk = jalankan_satu(t, pd, seed, FOLDER_HASIL / nama, threads, **kw)
            r, sr = rho_pcm(k, sk)
            with open(ringkasan, "a", newline="") as f:
                csv.writer(f).writerow([nama, pd, t, seed, k, sk, r, sr])
            print(f"     k_inf = {k:.5f} +/- {sk:.5f}   rho = {r:.0f} +/- {sr:.0f} pcm")


# ======================================================================
# 5. ANALISIS: delta rho, konstanta Doppler, FTC
# ======================================================================
def analisis(file=FOLDER_HASIL / "ringkasan.csv", T1=T_FUEL_NOM, T2=2500.0):
    """Untuk tiap P/D:
    - delta rho(T) = rho(T) - rho(T_nom), sigma = akar(s1^2 + s2^2)        (III.5, IV.7)
    - K_D utama dari dua titik T1 -> T2: K_D = delta rho / ln(T2/T1)       (III.9, IV.8)
    - FTC pada T_nom: alpha_F = K_D / T_nom                                 (III.7, IV.9)
    - K_D lokal untuk setiap pasangan temperatur berurutan                  (III.9)
    - K_D regresi berbobot rho = a + K_D ln T beserta chi-kuadrat tereduksi
    Hasil disimpan ke doppler.csv dan doppler_lokal.csv.
    """
    data = {}
    with open(file) as f:
        for r in csv.DictReader(f):
            data.setdefault(float(r["PD"]), []).append(
                (float(r["T_fuel_K"]), float(r["rho_pcm"]), float(r["sigma_rho_pcm"])))
    utama, lokal = [], []
    for pd in sorted(data):
        titik = sorted(data[pd])
        T = np.array([x[0] for x in titik])
        rho = np.array([x[1] for x in titik])
        s = np.array([x[2] for x in titik])
        print(f"\nP/D = {pd:.4f}  ({len(T)} titik temperatur)")
        ada_nom = np.isclose(T, T_FUEL_NOM)
        for Ti, ri, si in titik:
            if ada_nom.any():
                i_nom = int(np.argmax(ada_nom))
                d = ri - rho[i_nom]
                sd = math.hypot(si, s[i_nom]) if Ti != T[i_nom] else 0.0
                print(f"  T = {Ti:7.2f} K  rho = {ri:8.1f} +/- {si:4.1f}  "
                      f"delta rho = {d:7.1f} +/- {sd:4.1f} pcm")
            else:   # temperatur nominal belum disimulasikan untuk P/D ini
                print(f"  T = {Ti:7.2f} K  rho = {ri:8.1f} +/- {si:4.1f} pcm")
        # K_D lokal
        for i in range(len(T) - 1):
            ln = math.log(T[i + 1] / T[i])
            kd_l = (rho[i + 1] - rho[i]) / ln
            s_l = math.hypot(s[i], s[i + 1]) / ln
            lokal.append([pd, T[i], T[i + 1], kd_l, s_l])
            print(f"  K_D lokal {T[i]:7.2f}-{T[i+1]:7.2f} K = {kd_l:6.0f} +/- {s_l:3.0f} pcm")
        baris = [pd]
        # K_D utama (dua titik)
        j1 = np.where(np.isclose(T, T1))[0]; j2 = np.where(np.isclose(T, T2))[0]
        if len(j1) and len(j2):
            j1, j2 = j1[0], j2[0]
            ln = math.log(T2 / T1)
            kd = (rho[j2] - rho[j1]) / ln
            s_kd = math.hypot(s[j1], s[j2]) / ln
            ftc, s_ftc = kd / T_FUEL_NOM, s_kd / T_FUEL_NOM
            print(f"  K_D utama ({T1:.2f}->{T2:.0f} K) = {kd:.0f} +/- {s_kd:.0f} pcm   "
                  f"FTC(T_nom) = {ftc:.3f} +/- {s_ftc:.3f} pcm/K")
            baris += [kd, s_kd, ftc, s_ftc]
        else:
            baris += [float("nan")] * 4
        # K_D regresi
        if len(T) >= 3:
            x = np.log(T)
            A = np.vstack([np.ones_like(x), x]).T
            W = np.diag(1 / s**2)
            cov = np.linalg.inv(A.T @ W @ A)
            a, kd_r = cov @ A.T @ W @ rho
            sisa = rho - (a + kd_r * x)
            chi2r = float(sisa @ W @ sisa) / (len(T) - 2)
            print(f"  K_D regresi = {kd_r:.0f} +/- {math.sqrt(cov[1, 1]):.0f} pcm   "
                  f"chi2 tereduksi = {chi2r:.1f}")
            baris += [kd_r, math.sqrt(cov[1, 1]), chi2r]
        else:
            baris += [float("nan")] * 3
        utama.append(baris)
    folder = Path(file).parent
    with open(folder / "doppler.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["PD", "K_D_utama_pcm", "sigma_K_D_utama_pcm", "FTC_pcm_per_K",
                    "sigma_FTC", "K_D_regresi_pcm", "sigma_K_D_regresi_pcm", "chi2_tereduksi"])
        w.writerows(utama)
    with open(folder / "doppler_lokal.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["PD", "T_awal_K", "T_akhir_K", "K_D_lokal_pcm", "sigma_pcm"])
        w.writerows(lokal)


# ======================================================================
# 6. CEK GEOMETRI (tanpa menjalankan transport)
# ======================================================================
def cek_geometri():
    print(f"Pitch ekuivalen = {P_EKV:.5f} cm, P/D nominal = {PD_NOM:.4f}, "
          f"A_EM10 = {A_EM10:.6f} cm2")
    nea = {"bahan bakar": 0.4563, "kelongsong ODS": 0.1185, "EM10": 0.0814,
           "natrium": 0.2774}
    print("Fraksi volume P/D nominal vs NEA Tabel 2.5:")
    for k, v in fraksi_volume(PD_NOM).items():
        ref = f"  (NEA {nea[k]:.2%})" if k in nea else ""
        print(f"  {k:24s} {v:.2%}{ref}")
    for pd in PD_LIST:
        _, wna, wem = campuran_luar(pd)
        print(f"  P/D {pd:.4f}: p = {pd * D_PIN:.5f} cm, bobot Na = {wna:.4f}, "
              f"bobot EM10 = {wem:.4f}")


# ======================================================================
# 7. CEK KESAMAAN ANGKA DENGAN EXCEL SPESIFIKASI (hanya membandingkan)
# ======================================================================
def cek_excel(file="Spesifikasi_Model_MOX3600.xlsx", toleransi=1e-6):
    import re
    from openpyxl import load_workbook

    wb = load_workbook(file, data_only=True, read_only=True)
    beda = []
    jumlah = 0

    def banding(label, nilai_skrip, nilai_excel):
        nonlocal jumlah
        jumlah += 1
        if nilai_excel is None:
            beda.append(f"{label}: sel Excel kosong atau rumusnya belum dihitung "
                        f"(buka lalu simpan file di Excel); skrip = {nilai_skrip:.6g}")
            return
        x, y = float(nilai_skrip), float(nilai_excel)
        if abs(x - y) > toleransi * max(abs(x), abs(y), 1e-30):
            beda.append(f"{label}: skrip = {x:.6g}, Excel = {y:.6g}")

    # Kondisi Nominal (°C di kolom B)
    ws = wb["Kondisi Nominal"]
    banding("T struktur (K)", T_STRUKTUR, ws["B7"].value + 273.15)
    banding("T bahan bakar nominal (K)", T_FUEL_NOM, ws["B8"].value + 273.15)

    # Geometri C4:C11
    ws = wb["Geometri"]
    for sel, label, v in [("C4", "P_SA", P_SA), ("C5", "FF_out", FF_OUT),
                          ("C6", "t_duct", T_DUCT), ("C7", "N_pin", N_PIN),
                          ("C8", "r_co", R_CO), ("C9", "r_ci", R_CI),
                          ("C10", "r_f", R_F), ("C11", "r_h", R_H)]:
        banding(f"Geometri {label}", v, ws[sel].value)

    # Bahan bakar: nama OpenMC di kolom B, nilai lapisan tengah di kolom E
    ws = wb["Bahan Bakar"]
    di_excel = set()
    for r in range(5, 27):
        nama = ws.cell(r, 2).value
        if not nama:
            continue
        m_el = re.search(r"add_element '(\w+)'", nama)
        kunci = m_el.group(1) if m_el else nama.strip()
        di_excel.add(kunci)
        if kunci not in FUEL:
            beda.append(f"Bahan bakar {kunci}: ada di Excel, tidak ada di skrip")
            continue
        banding(f"Bahan bakar {kunci}", FUEL[kunci], ws.cell(r, 5).value)
    for kunci in set(FUEL) - di_excel:
        beda.append(f"Bahan bakar {kunci}: ada di skrip, tidak ada di Excel")

    # Struktur & pendingin: kolom B = EM10, C = ODS, D = Na (0 = tidak ada)
    ws = wb["Struktur Pendingin"]
    for kol, nama_mat, kamus in [(2, "EM10", EM10), (3, "ODS", ODS), (4, "Na", NA)]:
        di_excel = set()
        for r in range(5, 20):
            unsur, v = ws.cell(r, 1).value, ws.cell(r, kol).value
            if not unsur or not v:
                continue
            di_excel.add(unsur)
            if unsur not in kamus:
                beda.append(f"{nama_mat} {unsur}: ada di Excel, tidak ada di skrip")
            else:
                banding(f"{nama_mat} {unsur}", kamus[unsur], v)
        for unsur in set(kamus) - di_excel:
            beda.append(f"{nama_mat} {unsur}: ada di skrip, tidak ada di Excel")

    # Daftar variasi
    ws = wb["Variasi PD"]
    pd_excel = [ws.cell(r, 1).value for r in range(5, 10)]
    ws = wb["Variasi Temperatur"]
    t_excel = [ws.cell(r, 2).value for r in range(5, 11)]
    for label, skrip, excel in [("P/D", PD_LIST, pd_excel), ("Temperatur", T_LIST, t_excel)]:
        if len(skrip) != len(excel):
            beda.append(f"Daftar {label}: jumlah berbeda (skrip {len(skrip)}, Excel {len(excel)})")
        for i, (a, b) in enumerate(zip(skrip, excel), 1):
            banding(f"Daftar {label} no. {i}", a, b)
    wb.close()

    print(f"Dibandingkan {jumlah} angka dengan {file}")
    if beda:
        print(f"ADA {len(beda)} PERBEDAAN:")
        for b in beda:
            print("  -", b)
    else:
        print("Semua sama. Skrip dan Excel konsisten.")
    return len(beda)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--uji", action="store_true", help="satu run singkat di P/D dan T nominal")
    ap.add_argument("--analisis", action="store_true", help="hanya olah ringkasan.csv")
    ap.add_argument("--cek", action="store_true", help="cek geometri saja")
    ap.add_argument("--excel", action="store_true", help="bandingkan angka dengan Excel")
    ap.add_argument("--threads", type=int, default=None)
    a = ap.parse_args()
    if a.excel:
        cek_excel()
    elif a.cek:
        cek_geometri()
    elif a.uji:
        cek_geometri()
        k, sk = jalankan_satu(T_FUEL_NOM, PD_NOM, SEED_DASAR, "uji", a.threads,
                              particles=10_000, inactive=20, batches=70)
        r, sr = rho_pcm(k, sk)
        print(f"\nUJI: k_inf = {k:.5f} +/- {sk:.5f}, rho = {r:.0f} +/- {sr:.0f} pcm")
    elif a.analisis:
        analisis()
    else:
        jalankan_semua(threads=a.threads)
        analisis()
