# phase-transformation — prediksi fasa baja hasil las

Paket Python `phasetrans` memprediksi persentase **ferrite, pearlite, bainite dan
martensite** serta **kekerasan (HV)** pada satu titik logam las/HAZ, dari komposisi kimia
dan riwayat pendinginan. Paket ini dirancang untuk dipasangkan dengan
[weldsim-cloud](https://github.com/nurman137/weldsim-cloud): weld sim menghitung suhu,
`phasetrans` menghitung fasa.

Paket ini punya dua model:

- **Kinetik (tahap 2, bawaan):** diagram TTT dihitung dari komposisi dengan model Li
  et al. (1998). Transformasi diintegrasikan sepanjang kurva T(t) dengan aturan
  aditivitas Scheil, dan martensit dihitung dengan Koistinen–Marburger. Model ini
  menghasilkan diagram TTT, diagram CCT las, dan fraksi fasa untuk riwayat suhu apa
  pun, termasuk multi-pass.
- **Empiris (tahap 1, `--model empirical`):** fraksi martensit dari t8/5 (Yurioka).

> **Status: DEMO.** Belum divalidasi dengan metalografi atau uji kekerasan. Komposisi
> DH36 bawaan adalah nilai tipikal, bukan sertifikat material.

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

Opsi lain:
- `--steel a36` memakai komposisi A36 tipikal (DEMO); bawaannya `dh36`.
- `--composition file.json` memakai komposisi lain (wt%, kunci `C`, `Si`, `Mn`, ...).
- `--model empirical` memakai model tahap 1.
- `--bs-model steven_haynes` memilih rumus Bs lain, atau Bs langsung dalam °C
  (misalnya `--bs-model 531`). Lihat bagian Bs di bawah.
- `--shape 2D|3D` menentukan bentuk kurva sintetis untuk `--t85`.
- `--output` menulis `report.json`, `cct.png`, `ttt.png`, `phase_vs_t85.png`, dan
  `cooling_curve.png`.

API Python:

```python
from phasetrans import DH36_TYPICAL, simulate_cycle, rosenthal_curve, predict
t, T = rosenthal_curve(12.6, shape="2D")        # atau kurva T(t) dari weld sim
simulate_cycle(DH36_TYPICAL, t, T).percent()
# {'ferrite': 13.5, 'pearlite': 2.9, 'bainite': 83.5, 'martensite': 0.0, 'austenite': 0.0}
predict(DH36_TYPICAL, 12.6).percent()           # model empiris tahap 1
```

Dua jenis tracker menerima field suhu setiap langkah waktu, misalnya dari
`accepted_observer` di weldsim-cloud:
- **`KineticTracker`** (tahap 2) menyimpan keadaan fasa setiap sel dan
  mengintegrasikan transformasi secara langsung. Memorinya sebanding dengan jumlah sel,
  bukan jumlah sel × langkah waktu.
- **`ThermalTracker`** (tahap 1) hanya menyimpan Tpeak, t8/5 dan laju di 700 °C.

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

## Model kinetik (tahap 2)

Persamaan laju (bentuk umum seperti di dokumentasi COMSOL Metal Processing, dengan
pilihan Li et al.: a = 0,4, Cr = 0):

```
dX/dt = fG · fC · fT · |Tu − T|^m · X^{0.4(1−X)} · (1−X)^{0.4X}
```

| | ferrite | pearlite | bainite |
|---|---|---|---|
| fG | 2^(0,41 G) | 2^(0,32 G) | 2^(0,29 G) |
| 1/fC | exp(1 + 6,31C + 1,78Mn + 0,31Si + 1,12Ni + 2,70Cr + 4,06Mo) | exp(−4,25 + 4,12C + 4,36Mn + 0,44Si + 1,71Ni + 3,33Cr + 5,19√Mo) | exp(−10,23 + 10,18C + 0,85Mn + 0,55Ni + 0,90Cr + 0,36Mo) |
| fT | exp(−27,5 kcal/RT) | sama | sama |
| Tu, m | Ae3, 3 | Ae1, 3 | Bs, 2 |

Sumber: M. V. Li, D. V. Niebuhr, L. L. Meekisho, D. G. Atteridge, *Metall. Mater.
Trans. B* 29 (1998) 661–672. Koefisien dibaca dari gambar persamaan di dokumentasi
COMSOL Metal Processing ("Phase Transformation Functions").
- G: nomor ukuran butir austenit ASTM.
- T dalam kelvin, waktu dalam detik.
- Martensit: Koistinen–Marburger (1959), f = 1 − exp(−0,011 (Ms − T)).

Pilihan implementasi (semuanya DEMO):
- **Inkubasi:** dihitung dengan aturan aditivitas Scheil sampai X = 1 %, setelah itu
  memakai persamaan laju.
- **Reaksi bersamaan:** ferrite (T < Ae3), pearlite (T < Ae1) dan bainite (Ms < T < Bs)
  berjalan bersamaan dan berebut austenit yang tersisa. Ferrite dibatasi oleh batas
  para-ekuilibrium yang naik linear dari Ae3 ke Ae1.
- **Neraca karbon (DEMO):** 0,0218·F + 0,77·P ≤ C. Pearlite tidak bisa memuat
  karbon lebih banyak dari yang ada di baja. Tanpa batas ini, model menghasilkan
  44–72 % pearlite untuk A36, jauh di atas proporsi kesetimbangan (sekitar 23 %).
- **Saat pemanasan:** tidak ada reaksi. Di atas Ac1, produk berubah kembali menjadi
  austenit secara linear sampai Ac3. Austenitisasi penuh mereset seluruh riwayat
  transformasi, sehingga multi-pass ditangani dengan benar.
- **Ukuran butir:** diambil dari suhu puncak siklus austenit lewat tabel DEMO:
  ≥ 1400 °C → G 3, ≥ 1300 → 4, ≥ 1200 → 5, ≥ 1100 → 7, ≥ 1000 → 8, lainnya → 10.
  Belum ada model kinetika pertumbuhan butir.
- **Kekerasan:** Maynier, dari fraksi fasa dan laju pendinginan di 700 °C
  (as-quenched).
- **Indikator tempering** (pelunakan belum diterapkan):
  - parameter Hollomon–Jaffe P = T(18 + log t_jam) untuk martensit, dijumlahkan dengan
    waktu ekuivalen pada 100 °C ≤ T < Ac1;
  - suhu puncak pemanasan ulang di bawah Ac1.

  Keduanya dilaporkan di `KineticResult.tempering_P` / `temper_peak_C`, serta di
  `KineticTracker.hj_P` / `temper_peak`.
- **Martensit:** konstanta Koistinen–Marburger α = 0,011, terkonfirmasi di Oldenburg
  dkk., 6th European LS-DYNA Users' Conference.

### Pemilihan Bs (penting)

| Bs | Nilai DH36 | Hasil |
|---|---:|---|
| `kirkaldy` (bawaan): 656 − 58C − 35Mn − 75Si − 15Ni − 34Cr − 41Mo | 575 °C | martensit dominan pada t8/5 < 3 s, bainit pada 5–20 s, ferrite pada > 30 s |
| `steven_haynes`: 830 − 270C − 90Mn − 37Ni − 70Cr − 83Mo | 664 °C | hampir 100 % bainit bahkan pada t8/5 = 0,5 s; martensit tidak pernah terbentuk |

Rumus Bs Kirkaldy–Venugopalan (1983) dikutip dari literatur sekunder dan **belum
dicocokkan dengan paper aslinya**. Sumber sekunder bahkan berbeda versi: ada yang
menulis −35Mn −75Si (575 °C untuk DH36) dan ada yang −75Mn −35Si (531 °C). Pada peta las
weldsim-cloud, kandungan martensit fillet atas berubah 0 / 23 / 73 % untuk Bs 664 /
575 / 531 °C (lihat `docs/phase_map.md` di weldsim-cloud). Bs perlu dikalibrasi dengan
data CCT atau dilatometri DH36. Rumus ini dipilih sebagai bawaan karena milik
keluarga model Kirkaldy/Li dan memberi perilaku CCT yang masuk akal untuk baja C-Mn.
Dengan Bs Steven–Haynes, kinetika bainit Li menjadi terlalu cepat untuk baja ini.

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

Baris Yurioka, pembagian bainite : ferrite+pearlite, dan pearlite C/0,77 hanya
dipakai oleh model empiris (tahap 1).

Setiap hasil membawa daftar `warnings` yang menyebut asumsi atau batas validitas yang
terlampaui.

## Komposisi A36 tipikal (DEMO)

| C | Si | Mn | P | S | Cu | Ni | Cr | Mo |
|---|---|---|---|---|---|---|---|---|
| 0,18 | 0,22 | 0,85 | 0,015 | 0,010 | 0,15 | 0,05 | 0,05 | 0,01 |

Komposisi ini berada di dalam batas ASTM A36 untuk pelat ≤ 3/4 in: C ≤ 0,25, P ≤ 0,04,
S ≤ 0,05, Si ≤ 0,40 (batas seperti yang umum dikutip; cek edisi standar). Hasilnya:
CE_IIW = 0,347, Ac1 = 720 °C, Ac3 = 815 °C, Bs (Kirkaldy) = 596 °C, Ms = 435 °C.

Contoh butt joint pelat 10 mm (`results/a36_butt_smaw_demo`): SMAW 110 A × 23 V,
2 mm/s, η 0,8, menghasilkan 1,01 kJ/mm dan t8/5 = 10,5 s (EN 1011-2, 2D). Hasilnya
F 8,5 % / P 23,1 % / B 68,3 % / M 0 %, sekitar 227 HV. Parameter las ini contoh, bukan
WPS.

Komposisi A36 mirip AISI 1018/1020. Diagram CCT/TTT baja tersebut (misalnya ASM
*Atlas of Time-Temperature Diagrams*) bisa dipakai untuk mengkalibrasi Bs dan kinetika.

## Komposisi DH36 tipikal (DEMO)

| C | Si | Mn | P | S | Cu | Ni | Cr | Mo | Nb | Ti | Al | N |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0,14 | 0,30 | 1,40 | 0,015 | 0,005 | 0,02 | 0,02 | 0,02 | 0,005 | 0,03 | 0,01 | 0,03 | 0,005 |

Nilai ini dipilih di dalam batas umum kelas DH36. Hasilnya: CE_IIW = 0,381,
Pcm = 0,223, Ac1 = 717 °C, Ac3 = 831 °C, Bs = 664 °C, Ms = 437 °C. Ganti dengan
sertifikat pelat yang sebenarnya bila tersedia.

## Contoh hasil (komit di `results/`)

| Kasus | Model | Zona | t8/5 (s) | F | P | B | M | HV |
|---|---|---|---:|---:|---:|---:|---:|---:|
| EN 1011-2, SMAW 230 A × 24 V × 0,7, 2,5 mm/s, tebal 12 mm, fillet T | kinetik | CGHAZ | 12,6 | 13,5 | 2,9 | 83,5 | 0 | 246 |
| sama | empiris | CGHAZ | 12,6 | 16,9 | 3,8 | 64,0 | 15,3 | 259 (Maynier) / 246 (Yurioka) |
| weldsim-cloud, box `upper_fillet` (radiation_suite/full_e08) | kinetik | FZ | 2,2 | 2,1 | 0 | 8,7 | 89,2 | 390 |
| weldsim-cloud, box `turn_end_centre` | kinetik | FZ | 7,5 | 3,8 | 0,8 | 78,6 | 16,8 | 289 |

Pada t8/5 12,6 s, kedua model memberi kekerasan yang sama (246 HV). Perbedaannya, model
empiris memprediksi 15 % martensit, sedangkan model kinetik 0 %.

Kurva weldsim berasal dari rata-rata volume "box ukur" pada mesh lama yang kasar. Kurva
ini dipakai hanya untuk menguji alur data, bukan sebagai prediksi fisik. t8/5 box fillet
(2,2 s) jauh lebih pendek dari EN 1011-2 (12,6 s). Selisih ini perlu diperiksa saat
integrasi, misalnya dengan probe per sel pada mesh kaki las yang halus.

## Batasan

- Hanya untuk baja karbon/paduan rendah (rentang Maynier: C 0,1–0,5 %, Mn ≤ 2 %, ...).
- Tidak memodelkan:
  - kinetika pertumbuhan butir (hanya tabel);
  - dilusi filler di FZ;
  - pengayaan karbon di ICHAZ;
  - tempering martensit akibat pemanasan ulang di bawah Ac1;
  - pergeseran Ac1/Ac3 akibat pemanasan cepat;
  - ferrite acicular di logam las (model Li dibuat untuk baja tempa).
- Model empiris: titik dengan Tpeak antara Ac1 dan 800 °C tidak punya t8/5, sehingga
  ditandai `incomplete` di `ThermalTracker`. Model kinetik tidak punya batasan ini.
- Akurasi fraksi fasa model empiris seperti ini umumnya ±10–15 % (lebih buruk di luar
  rentang data asal).

## Rencana berikutnya

1. **Adapter weldsim-cloud:** sudah tersedia di modul `weldsim.phase_map`. Modul ini
   memasang `KineticTracker` di `accepted_observer`, atau memutar ulang arsip
   `fields_*.npz`, lalu menghasilkan peta fasa per sel dan penampang kaki las.
2. Verifikasi rumus Bs Kirkaldy dari paper asli, lalu kalibrasi dengan data CCT/SH-CCT
   DH36 dari literatur.
3. Validasi dengan data kekerasan/metalografi DH36 bila tersedia.
