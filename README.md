# Simulasi Pendulum Ganda: Dinamika Rotasi dan Butterfly Effect


Repositori ini berisi kode simulasi interaktif berbasis **Python** dan **PySide6** untuk menganalisis dinamika rotasi pada sistem pendulum ganda (*double pendulum*) serta mendemonstrasikan fenomena kepekaan terhadap kondisi awal (**Butterfly Effect**).

Proyek ini merupakan implementasi komputasi dari laporan penelitian:
> **"Analisis Dinamika Rotasi pada Pendulum Ganda dan Hubungannya dengan Butterfly Effect"**  
> *Naufal Alfattih, Habil Arlian Asrori* — Program Studi Teknik Instrumentasi, Institut Teknologi Sepuluh Nopember (ITS), Surabaya.

---

## Daftar Isi
1. [Ringkasan Penelitian (Paper)](#1-ringkasan-penelitian-paper)
2. [Formulasi Fisika & Matematika](#2-formulasi-fisika--matematika)
3. [Temuan Utama Eksperimen](#3-temuan-utama-eksperimen)
4. [Arsitektur Kode Program](#4-arsitektur-kode-program)
5. [Instalasi & Cara Menjalankan](#5-instalasi--cara-menjalankan)
6. [Fitur Antarmuka (GUI)](#6-fitur-antarmuka-gui)
7. [Referensi](#7-referensi)

---

## 1. Ringkasan Penelitian (Paper)

Pendulum ganda adalah sistem mekanika deterministik yang terdiri dari dua batang kaku tak bermassa dan dua massa titik yang bergerak dalam satu bidang vertikal tanpa gesekan maupun hambatan udara. Meskipun dibangun dari prinsip dasar dinamika rotasi ($\sum \tau = I\alpha$), kopel non-linear antar kedua batang menghasilkan perilaku kaotik yang sangat peka terhadap kondisi awal.

**Tujuan utama studi dan simulasi ini meliputi:**
* Menurunkan dan menghitung percepatan sudut ($\alpha_1, \alpha_2$), kecepatan sudut ($\omega_1, \omega_2$), sudut ($\theta_1, \theta_2$), serta koordinat lintasan massa secara numerik.
* Memvalidasi hasil integrasi numerik terhadap perhitungan analitik/tangan pada saat awal ($t = 0$) serta memeriksa kekekalan energi mekanik ($E = T + V$).
* Membuktikan fenomena **Butterfly Effect** dengan membandingkan dua sistem pendulum identik yang hanya memiliki perbedaan sudut awal sangat kecil ($\varepsilon$).

---

## 2. Formulasi Fisika & Matematika

### Koordinat Posisi
Dengan titik tumpu utama di $(0,0)$ dan sudut $\theta_1, \theta_2$ diukur dari garis vertikal ke bawah:

$$x_1 = l_1 \sin\theta_1, \quad y_1 = -l_1 \cos\theta_1$$

$$x_2 = x_1 + l_2 \sin\theta_2, \quad y_2 = y_1 - l_2 \cos\theta_2$$

### Persamaan Gerak (Matriks Massa & Gaya)
Dengan mendefinisikan selisih sudut $\Delta = \theta_1 - \theta_2$, persamaan torsi terkopel disusun ke dalam bentuk sistem persamaan linear $\mathbf{M}\vec{\alpha} = \vec{f}$:

$$\begin{bmatrix} (m_1 + m_2)l_1^2 & m_2 l_1 l_2 \cos\Delta \\ m_2 l_1 l_2 \cos\Delta & m_2 l_2^2 \end{bmatrix} \begin{bmatrix} \alpha_1 \\ \alpha_2 \end{bmatrix} = \begin{bmatrix} -m_2 l_1 l_2 \sin\Delta\,\omega_2^2 - (m_1 + m_2)g l_1 \sin\theta_1 \\ m_2 l_1 l_2 \sin\Delta\,\omega_1^2 - m_2 g l_2 \sin\theta_2 \end{bmatrix}$$

### Validasi Analitik ($t = 0$)
Untuk parameter baku $m_1 = m_2 = 1\text{ kg}$, $l_1 = l_2 = 1\text{ m}$, $g = 9.81\text{ m/s}^2$, serta kondisi awal diam $\theta_1(0) = 120^\circ$, $\theta_2(0) = -10^\circ$:
* **Percepatan sudut awal:** $\alpha_1(0) = -10.018\text{ rad/s}^2$ dan $\alpha_2(0) = -4.736\text{ rad/s}^2$.
* **Konsistensi numerik:** Pada $t = 0.01\text{ s}$, sudut menjadi $\theta_1 = 119.9713^\circ$ dan $\theta_2 = -10.0136^\circ$ (identik hingga 4 angka di belakang koma dengan hitungan tangan).
* **Kekekalan energi:** Drift energi relatif maksimum selama $12\text{ s}$ berada pada orde $\sim 10^{-8}$, membuktikan akurasi solver numerik.

---

## 3. Temuan Utama Eksperimen

Dalam paper, dilakukan perbandingan antara **Pendulum A** ($\theta_1(0) = 120.0^\circ$) dan **Pendulum B** ($\theta_1(0) = 120.5^\circ$, selisih $0.5^\circ$ atau $\approx 0.42\%$):

| Waktu $t$ (s) | $\theta_{2,A}$ ($^\circ$) | $\theta_{2,B}$ ($^\circ$) | Selisih $B - A$ ($^\circ$) | Keterangan Fase Gerak |
| :---: | :---: | :---: | :---: | :--- |
| **0.0** | $-10.00$ | $-10.00$ | $0.00$ | Kondisi awal identik pada batang ke-2 |
| **2.0** | $-26.77$ | $-26.80$ | $-0.04$ | Gerak kedua pendulum masih berimpit |
| **4.0** | $372.99$ | $369.65$ | $-3.34$ | Batang ke-2 berputar > 1 putaran penuh |
| **6.0** | $150.35$ | $153.29$ | $2.94$ | Pola lintasan mulai menyimpang |
| **8.0** | $35.65$ | $77.75$ | $42.10$ | Divergensi sudut membesar drastis |
| **10.0** | $-142.18$ | $10.13$ | $152.31$ | Posisi kuadran berlawanan |
| **12.0** | $153.02$ | $-142.89$ | $-295.91$ | **Butterfly Effect** terlihat jelas |

> **Catatan Parameter Default pada Kode:** Pada skrip GUI `simulasi_pendulum.py`, selisih bawaan ($\varepsilon$) diatur ke `0.1°` (dapat diubah langsung melalui panel *Pengaturan* ke `0.5°`, `0.001°`, atau nilai kustom lainnya untuk mereplikasi tabel di atas).

---

## 4. Arsitektur Kode Program

Kode disusun dalam satu berkas modular (`simulasi_pendulum.py`) yang terbagi menjadi enam bagian utama:

* **Bagian A — Parameter dan Kondisi Awal (`Params`, `Initial`):**  
  Menggunakan `@dataclass` untuk menyimpan parameter fisis ($m_1, m_2, l_1, l_2, g$) dengan validasi nilai positif serta vektor keadaan awal $[\theta_1, \theta_2, \omega_1, \omega_2]$ dalam radian.
* **Bagian B — Perhitungan Fisika (`positions`, `mass_matrix_and_force`, `acceleration`, `simulate`):**  
  Menyelesaikan persamaan linear percepatan sudut menggunakan `numpy.linalg.solve` dan mengintegrasikan ODE menggunakan `scipy.integrate.solve_ivp` dengan metode **DOP853** (Runge-Kutta orde 8 adaptif, `rtol=1e-10`, `atol=1e-12`).
* **Bagian C — Grafik (`plot_angles`, `plot_trajectory`):**  
  Menghasilkan visualisasi perbandingan sudut $\theta_1(t), \theta_2(t)$ (lengkap dengan penanda waktu saat $\vert{}\Delta\theta_2\vert{} > 5^\circ$) serta lintasan spasial $(x_2, y_2)$ massa kedua.
* **Bagian D — Animasi (`angles_at`, `PendulumCanvas`):**  
  Menggunakan **interpolasi Hermite kubik** untuk menghasilkan gerakan halus di antara sampel solver, serta teknik *blitting* Matplotlib agar animasi berjalan stabil pada ~60 FPS.
* **Bagian E — Tampilan GUI (`MainWindow`, `Editor`, `Worker`, `GraphTab`):**  
  Antarmuka desktop berbasis **PySide6** dengan *multithreading* (`QThread`) agar proses komputasi numerik tidak membekukan jendela utama.
* **Bagian F — Entry Point (`__main__`):**  
  Inisialisasi `QApplication` dan eksekusi jendela utama.

---

## 5. Instalasi & Cara Menjalankan

### Prasyarat
Pastikan Anda memiliki **Python 3.9** atau versi lebih baru, lalu pasang pustaka yang dibutuhkan:

```bash
pip install numpy scipy matplotlib PySide6
```

### Menjalankan Simulasi
Simpan kode sebagai `simulasi_pendulum.py` dan jalankan perintah berikut di terminal:

```bash
python simulasi_pendulum.py
```

---

## 6. Fitur Antarmuka (GUI)

1. **Panel Kiri (Input & Pengaturan):**
   * Atur massa ($m_1, m_2$), panjang batang ($l_1, l_2$), gravitasi ($g$), serta sudut dan kecepatan sudut awal untuk **Pendulum A** dan **Pendulum B**.
   * **Preset Butterfly Effect:** Tombol cepat `Set B = A, θ₁ + ε` untuk menyalin parameter A ke B dengan menambahkan gangguan kecil $\varepsilon$ (dalam derajat).
2. **Panel Tengah (Simulasi & Grafik):**
   * **Tab Simulasi A | B:** Menampilkan animasi dua pendulum secara berdampingan lengkap dengan bayangan (*ghost*) pendulum lawan sebagai pembanding langsung. Dilengkapi kontrol *Start*, *Pause*, *Resume*, *Reset*, *Clear Trajectory*, dan pengatur kecepatan putar (`0.25×` hingga `4×`).
   * **Tab Grafik:** Menampilkan kurva *Angular Displacement* dan *Trajectory* yang dilengkapi `NavigationToolbar2QT` (zoom, geser, dan ekspor gambar PNG/PDF).
3. **Panel Kanan (Live Monitoring):**
   * Menampilkan nilai *real-time* untuk waktu $t$, sudut ($\theta_1, \theta_2$), kecepatan sudut ($\omega_1, \omega_2$), percepatan sudut ($\alpha_1, \alpha_2$), posisi Kartesius $(x_1, y_1, x_2, y_2)$, serta selisih sudut terbungkus $(\Delta\theta_1, \Delta\theta_2)$.

---

## 7. Referensi

1. T. Shinbrot, C. Grebogi, J. Wisdom, and J. A. Yorke, *"Chaos in a double pendulum,"* American Journal of Physics, vol. 60, no. 6, pp. 491–499, 1992.
2. T. Stachowiak and T. Okada, *"A numerical analysis of chaos in the double pendulum,"* Chaos, Solitons & Fractals, vol. 29, no. 2, pp. 417–422, 2006.
3. D. Dudkowski, J. Wojewoda, K. Czołczyński, and T. Kapitaniak, *"Is it really chaos? The complexity of transient dynamics of double pendula,"* Nonlinear Dynamics, vol. 102, pp. 759–770, 2020.
4. SciPy Developers, *`scipy.integrate.solve_ivp` Documentation*, SciPy Reference Guide.