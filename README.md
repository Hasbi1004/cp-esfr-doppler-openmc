# CP-ESFR OpenMC — Konstanta Doppler Pin-Cell Teras Oksida

Skrip dan notebook OpenMC untuk skripsi **Analisis Pengaruh Temperatur Bahan Bakar dan Rasio
Pitch-to-Diameter (P/D) terhadap Kinerja Neutronik Teras Reaktor CP-ESFR Berbasis OpenMC**,
Departemen Teknik Nuklir dan Teknik Fisika, Universitas Gadjah Mada.

Model berupa pin-cell heksagonal berbatas reflektif dari teras oksida MOX-3600 (benchmark
OECD/NEA, zona dalam, lapisan aksial tengah, awal siklus).

## Variasi yang disimulasikan

| Parameter | Nilai |
|---|---|
| Rasio P/D | 1,12; 1,15; 1,1894 (nominal); 1,21; 1,25 |
| Temperatur bahan bakar | 600; 900; 1200; 1500,15 (nominal); 2000; 2500 K |

Total 30 simulasi (5 P/D × 6 temperatur), ditambah 2 simulasi ulang P/D 1,25 pada 2000 K dan 2500 K.

## Isi repository

| Berkas | Isi |
|---|---|
| `model_mox3600.py` | Material, geometri pin-cell, pengaturan simulasi, 30 run, dan analisis K_D |
| `rerun_pd125.py` | Simulasi ulang P/D 1,25 dengan seed berbeda untuk uji statistik |
| `analisis_hasil.ipynb` | Pengolahan data, tabel, dan grafik Bab V |
| `hasil/` | Ringkasan k_inf, reaktivitas, dan konstanta Doppler setiap simulasi |
| `tabel_bab5/` | Tabel Bab V hasil keluaran notebook (CSV) |
| `gambar_bab5/` | Gambar Bab V hasil keluaran notebook (PNG) |

## Pengaturan simulasi

- 100.000 partikel per batch, 600 batch (100 inaktif + 500 aktif)
- Entropi Shannon pada mesh 4 × 4 × 20 untuk uji konvergensi sumber fisi
- Interpolasi temperatur dengan data *windowed multipole*
- Tally fluks pada struktur energi ECCO untuk spektrum neutron

## Kebutuhan perangkat

| Komponen | Versi yang dipakai |
|---|---|
| OpenMC | 0.15.3 |
| Pustaka data nuklir | ENDF/B-VII.1 (HDF5, dengan data WMP) |
| Python | 3.14 dengan numpy, scipy, pandas, matplotlib, uncertainties, openpyxl |
| Lingkungan | Ubuntu (WSL) |

## Cara menjalankan

```bash
export OPENMC_CROSS_SECTIONS=/path/to/endfb-vii.1-hdf5/cross_sections.xml
python model_mox3600.py --uji        # satu run singkat untuk cek model
python model_mox3600.py              # 30 run beserta analisis
python model_mox3600.py --analisis   # hanya mengolah hasil yang sudah ada
python rerun_pd125.py                # simulasi ulang P/D 1,25
jupyter notebook analisis_hasil.ipynb
```

## Catatan

- Notebook disimpan beserta keluarannya sebagai bukti keterlacakan hasil.
- Berkas keluaran OpenMC (`statepoint.*.h5`, `summary.h5`) dan pustaka data nuklir tidak
  disertakan karena ukurannya besar; berkas tersebut dapat dibuat ulang dengan skrip di atas.
