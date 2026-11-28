# phase-transformation — prediksi fasa baja hasil las (tahap 1)

Paket Python `phasetrans` memprediksi persentase **ferrite, pearlite, bainite dan
martensite** serta **kekerasan (HV)** pada satu titik logam las/HAZ, dari komposisi kimia
dan riwayat pendinginan. Paket ini dirancang untuk dipasangkan dengan
[weldsim-cloud](https://github.com/nurman137/weldsim-cloud): weld sim menghitung suhu,
`phasetrans` menghitung fasa.

> **Status: tahap 1, empiris, DEMO.** Belum divalidasi dengan metalografi atau uji
> kekerasan. Komposisi DH36 bawaan adalah nilai tipikal, bukan sertifikat material.

## Cara pakai

```sh
bash run_demo.sh          # venv + install + tes + 3 contoh
```

Atau, setelah `pip install -e .`:

```sh
# 1) dari t8/5 langsung (opsional laju pendinginan di 700 °C dan suhu puncak)
python -m phasetrans --t85 12 --rate700 30 --peak 1350

# 2) dari parameter las (t8/5 analitik EN 1011-2 Annex D)
python -m phasetrans --weld --current 230 --voltage 24 --speed 2.5 \
       --efficiency 0.7 --thickness 12 --preheat 20 --joint fillet_t_joint

# 3) dari kurva suhu T(t) (CSV: time_s,temp_C), misalnya hasil weldsim-cloud
python -m phasetrans --curve examples/weldsim_upper_fillet.csv --output results/contoh
```

Opsi `--composition file.json` memakai komposisi lain (wt%, kunci `C`, `Si`, `Mn`, ...).
Opsi `--output` menulis `report.json`, `phase_vs_t85.png` dan (untuk `--curve`)
`cooling_curve.png`.

API Python:

```python
from phasetrans import DH36_TYPICAL, predict, summarize_cycle, ThermalTracker
r = predict(DH36_TYPICAL, t85_s=12.6, rate700_K_s=33.6, peak_C=1350)
r.percent()   # {'ferrite': 16.9, 'pearlite': 3.8, 'bainite': 64.0, 'martensite': 15.3}
```

`ThermalTracker` menerima field suhu tiap langkah waktu, misalnya dari
`accepted_observer` di weldsim-cloud. Tracker hanya menyimpan Tpeak, t8/5 dan laju di
700 °C per sel, lalu `phase_map()` menghasilkan peta fasa 3D.

## Alur perhitungan

```
komposisi ──► Ac1, Ac3, Bs, Ms ─────────────┐
T(t) / t8/5 ─► Tpeak, t8/5, laju 700 °C ────┤
                                            ▼
     zona (FZ / CGHAZ / FGHAZ / ICHAZ / SCHAZ-BM) + fraksi austenit
                                            ▼
     fraksi martensit (Yurioka) ─► sisa dibagi bainite : ferrite+pearlite
                                            ▼
     kekerasan: Maynier (tertimbang fraksi) dan Yurioka (langsung)
```

## Model dan sumber

| Bagian | Model | Sumber | Status |
|---|---|---|---|
| Ac1, Ac3, Ms | Andrews (1965) | JISI 203, 721–727 | literatur; nilai pemanasan lambat |
| Bs | Steven & Haynes (1956) | JISI 183, 349–359 | literatur |
| t8/5 analitik | EN 1011-2 Annex D (2D/3D, faktor sambungan F2/F3) | standar | literatur |
| t8/5 dari kurva | penurunan terakhir melewati 800 °C, lalu penurunan pertama melewati 500 °C | — | pemanasan ulang < 800 °C tidak mengubah t8/5 |
| Fraksi martensit | transisi arctan antara tM (100 % M) dan tB (0 % M), CE_I dan CE_III | Yurioka, IIW Doc. IX-2058-03 (2003), Pers. 2–10 | **koefisien dicocokkan untuk logam las C < 0,10 %; untuk HAZ DH36 = ekstrapolasi DEMO** |
| Bainite : ferrite+pearlite | naik log-linear dari √(tM·tB) ke 10·tB | — | **heuristik DEMO, diganti kinetika di tahap 2** |
| Pearlite dalam F+P | lever para-ekuilibrium C/0,77 | — | DEMO |
| Zona ICHAZ | fraksi austenit linear antara Ac1 dan Ac3, tanpa pengayaan karbon | — | DEMO |
| Batas CGHAZ/FGHAZ | 1100 °C | — | DEMO |
| Solidus (batas FZ) | 1471,85 °C | sama dengan weldsim-cloud (DH36, literatur) | literatur |
| Kekerasan per fasa | Maynier, Jungmann & Dollet (1978), laju di 700 °C dalam K/h | koefisien dari source MAP_STEEL_HARDP (Cambridge) | literatur |
| Kekerasan langsung | HM = 884C+294, HB = 145+130·tanh(2,65·CE_II−0,69) | Yurioka IX-2058-03 | sama seperti baris fraksi martensit |

Setiap hasil membawa daftar `warnings` yang menyebut asumsi atau batas validitas yang
terlampaui.

## Komposisi DH36 tipikal (DEMO)

| C | Si | Mn | P | S | Cu | Ni | Cr | Mo | Nb | Ti | Al | N |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,14 | 0,30 | 1,40 | 0,015 | 0,005 | 0,02 | 0,02 | 0,02 | 0,005 | 0,03 | 0,01 | 0,03 | 0,005 |

Nilai ini dipilih di dalam batas umum kelas DH36. Hasilnya: CE_IIW = 0,381,
Pcm = 0,223, Ac1 = 717 °C, Ac3 = 831 °C, Bs = 664 °C, Ms = 437 °C. Ganti dengan
sertifikat pelat yang sebenarnya bila tersedia.

## Contoh hasil (komit di `results/`)

| Kasus | Zona | t8/5 (s) | F | P | B | M | HV Maynier | HV Yurioka |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| EN 1011-2, SMAW 230 A × 24 V × 0,7, 2,5 mm/s, tebal 12 mm, fillet T | CGHAZ | 12,6 | 16,9 | 3,8 | 64,0 | 15,3 | 259 | 246 |
| weldsim-cloud, box `upper_fillet` (radiation_suite/full_e08) | FZ | 2,2 | 0 | 0 | 29,3 | 70,7 | 374 | 358 |
| weldsim-cloud, box `turn_end_centre` | FZ | 7,5 | 7,9 | 1,7 | 62,3 | 28,1 | 296 | 272 |

Kurva weldsim berasal dari rata-rata volume "box ukur" pada mesh lama yang kasar. Kurva
ini dipakai hanya untuk menguji alur data, bukan sebagai prediksi fisik. t8/5 box fillet
(2,2 s) jauh lebih pendek dari EN 1011-2 (12,6 s). Selisih ini perlu diperiksa saat
integrasi, misalnya dengan probe per sel pada mesh kaki las yang halus.

## Batasan

- Hanya untuk baja karbon/paduan rendah (rentang Maynier: C 0,1–0,5 %, Mn ≤ 2 %, ...).
- Tidak memodelkan: pertumbuhan butir austenit, dilusi filler di FZ, pengayaan karbon
  di ICHAZ, tempering multi-pass, austenit sisa, pergeseran Ac1/Ac3 akibat pemanasan
  cepat.
- Titik dengan Tpeak antara Ac1 dan 800 °C tidak punya t8/5, sehingga ditandai
  `incomplete` di `ThermalTracker`.
- Akurasi fraksi fasa model empiris seperti ini umumnya ±10–15 % (lebih buruk di luar
  rentang data asal).

## Rencana berikutnya

1. **Tahap 2:** TTT dari komposisi (Kirkaldy / Li et al.) dan aturan aditivitas Scheil
   untuk menghasilkan diagram CCT dan fraksi fasa. Tahap ini menggantikan heuristik
   bainite : ferrite+pearlite.
2. **Adapter weldsim-cloud:** `ThermalTracker` dipasang di `accepted_observer`, lalu
   menghasilkan peta fasa penampang kaki las.
3. Validasi dengan data kekerasan/metalografi DH36 bila tersedia.
