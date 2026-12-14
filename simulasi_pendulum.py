"""SIMULASI PENDULUM GANDA: dinamika rotasi dan lintasan (satu berkas).

Bagian A  Parameter dan kondisi awal
Bagian B  Perhitungan fisika  (posisi, torsi/inersia, percepatan sudut, integrasi)
Bagian C  Grafik              (sudut terhadap waktu, lintasan massa kedua)
Bagian D  Animasi             (kanvas pendulum, interpolasi dari data solver)
Bagian E  Tampilan            (jendela PySide6: input, animasi, grafik, angka live)
Bagian F  Menjalankan

Jalankan:  python simulasi_pendulum.py
"""
import math
import os
import sys
from dataclasses import dataclass, replace

os.environ.setdefault("QT_API", "pyside6")
import numpy as np
from scipy.integrate import solve_ivp
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from PySide6.QtCore import Qt, QThread, QTimer, QElapsedTimer, Signal
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
                               QFormLayout, QGroupBox, QTabWidget, QSplitter, QDoubleSpinBox, QComboBox,
                               QPushButton, QLabel, QCheckBox, QMessageBox)


# =============================================================================
# A. PARAMETER DAN KONDISI AWAL  (sudut dalam radian, sudut absolut dari vertikal bawah)
# =============================================================================
@dataclass
class Params:
    m1: float = 1.0      # kg
    m2: float = 1.0      # kg
    l1: float = 1.0      # m
    l2: float = 1.0      # m
    g: float = 9.81      # m/s^2

    def validate(self):
        for k, v in vars(self).items():
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"Parameter {k} harus positif (nilai: {v}).")


@dataclass
class Initial:
    theta1: float = math.radians(120.0)
    theta2: float = math.radians(-10.0)
    omega1: float = 0.0
    omega2: float = 0.0

    def as_array(self):
        return [self.theta1, self.theta2, self.omega1, self.omega2]


# =============================================================================
# B. PERHITUNGAN FISIKA
# =============================================================================
def positions(theta1, theta2, p):
    """Posisi massa (tumpuan di (0,0)): x = l sin(theta), y = -l cos(theta)."""
    x1 = p.l1 * np.sin(theta1)
    y1 = -p.l1 * np.cos(theta1)
    x2 = x1 + p.l2 * np.sin(theta2)
    y2 = y1 - p.l2 * np.cos(theta2)
    return x1, y1, x2, y2


def mass_matrix_and_force(y, p):
    """Menyusun M [alpha1, alpha2]^T = [f1, f2]^T (persamaan torsi sigma-tau = I*alpha)."""
    th1, th2, w1, w2 = y
    d = th1 - th2                                    # Delta = theta1 - theta2
    a = (p.m1 + p.m2) * p.l1**2
    b = p.m2 * p.l1 * p.l2 * np.cos(d)
    c = p.m2 * p.l2**2
    M = np.array([[a, b], [b, c]])
    f1 = -p.m2 * p.l1 * p.l2 * np.sin(d) * w2**2 - (p.m1 + p.m2) * p.g * p.l1 * np.sin(th1)
    f2 = p.m2 * p.l1 * p.l2 * np.sin(d) * w1**2 - p.m2 * p.g * p.l2 * np.sin(th2)
    return M, np.array([f1, f2])


def acceleration(y, p):
    """Percepatan sudut alpha1, alpha2 (rad/s^2)."""
    M, f = mass_matrix_and_force(y, p)
    return np.linalg.solve(M, f)


def ode(t, y, p):
    """y = [theta1, theta2, omega1, omega2]  ->  dy/dt = [omega1, omega2, alpha1, alpha2]."""
    a1, a2 = acceleration(y, p)
    return [y[2], y[3], a1, a2]


@dataclass
class Result:
    t: np.ndarray        # waktu (s)
    y: np.ndarray        # (4, N): theta1, theta2, omega1, omega2
    alpha: np.ndarray    # (2, N): alpha1, alpha2
    p: Params
    ic: Initial

    def positions(self):
        return positions(self.y[0], self.y[1], self.p)


def simulate(p, ic, duration=12.0, dt_out=0.01, rtol=1e-10, atol=1e-12):
    """Integrasi alpha -> omega -> theta (DOP853, langkah adaptif). Keluaran tiap dt_out detik."""
    p.validate()
    t_eval = np.arange(int(round(duration / dt_out)) + 1) * dt_out
    sol = solve_ivp(ode, (0.0, t_eval[-1]), ic.as_array(), method="DOP853",
                    t_eval=t_eval, rtol=rtol, atol=atol, args=(p,))
    alpha = np.array([acceleration(sol.y[:, i], p) for i in range(sol.y.shape[1])]).T
    return Result(sol.t, sol.y, alpha, p, ic)


def angle_diff(a, b):
    """Selisih sudut b - a dibungkus ke [-pi, pi]."""
    d = b - a
    return np.arctan2(np.sin(d), np.cos(d))


# =============================================================================
# C. GRAFIK  (dipakai oleh jendela dan bisa dipakai sendiri dengan Figure biasa)
# =============================================================================
CA, CB = "#1f77b4", "#d62728"


def plot_angles(fig, A, B):
    """theta1(t) dan theta2(t): pendulum A dan B ditumpuk."""
    axs = fig.subplots(1, 2, sharex=True)
    idx = np.nonzero(np.degrees(abs(A.y[1] - B.y[1])) > 5.0)[0]       # kapan selisih theta2 > 5 derajat
    for ax, k, lab in zip(axs, (0, 1), ("θ₁", "θ₂")):
        ax.plot(A.t, np.degrees(A.y[k]), color=CA, lw=1.8, label="Pendulum A")
        ax.plot(B.t, np.degrees(B.y[k]), color=CB, lw=1.2, ls="--", label="Pendulum B")
        if idx.size:
            ax.axvline(A.t[idx[0]], color="gray", ls=":", label=f"|Δθ₂| > 5° pada t = {A.t[idx[0]]:.2f} s")
        ax.set_title(f"{lab}(t): A vs B")
        ax.set_xlabel("Waktu (s)")
        ax.set_ylabel("Sudut (derajat)")
        ax.grid(alpha=0.3)
        ax.legend()


def plot_trajectory(fig, A, B):
    """Lintasan massa kedua: A (kiri) dan B (kanan)."""
    axs = fig.subplots(1, 2, sharex=True, sharey=True)
    for ax, r, c, n in zip(axs, (A, B), (CA, CB), ("A", "B")):
        _, _, x2, y2 = r.positions()
        ax.plot(x2, y2, color=c, lw=0.9)
        ax.plot(x2[0], y2[0], "o", color="green", label="awal")
        ax.plot(x2[-1], y2[-1], "s", color=c, label="akhir")
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"Lintasan massa kedua: Pendulum {n}")
        ax.set_xlabel("x₂ (m)")
        ax.set_ylabel("y₂ (m)")
        ax.grid(alpha=0.3)
        ax.legend()


# =============================================================================
# D. ANIMASI  (posisi dari data solver; antar sampel diinterpolasi Hermite memakai theta dan omega)
# =============================================================================
def angles_at(res, t):
    """theta1, theta2 pada waktu kontinu t (interpolasi Hermite kubik antar dua sampel solver)."""
    dt = res.t[1] - res.t[0]
    i = max(0, min(int(t / dt), len(res.t) - 2))
    s = min(max((t - res.t[i]) / dt, 0.0), 1.0)
    h00, h10, h01, h11 = 2*s**3 - 3*s**2 + 1, s**3 - 2*s**2 + s, -2*s**3 + 3*s**2, s**3 - s**2
    y = res.y
    return tuple(h00*y[k, i] + h10*dt*y[k+2, i] + h01*y[k, i+1] + h11*dt*y[k+2, i+1] for k in (0, 1))


class PendulumCanvas(FigureCanvasQTAgg):
    """Satu area animasi. Hanya objek bergerak yang digambar ulang (blitting) agar halus."""
    def __init__(self, name, color):
        self.fig = Figure(figsize=(5, 5), layout="constrained")
        super().__init__(self.fig)
        self.name, self.color, self.me, self.other, self.trail_start, self._bg = name, color, None, None, 0, None
        ax = self.ax = self.fig.add_subplot(111)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.3)
        ax.set_xlabel("x (m)", fontsize=8); ax.set_ylabel("y (m)", fontsize=8); ax.tick_params(labelsize=7)
        ax.plot([0], [0], "s", color="black", ms=8)                                   # tumpuan
        self.ghost, = ax.plot([], [], "--o", color="#999999", lw=1.2, ms=5, alpha=0.6)   # pendulum lawan
        self.trail, = ax.plot([], [], color=color, lw=1.0, alpha=0.75)                   # jejak massa 2
        self.rods, = ax.plot([], [], "-", color="#333333", lw=2.5)
        self.m1, = ax.plot([], [], "o", color=color, ms=12, alpha=0.55)
        self.m2, = ax.plot([], [], "o", color=color, ms=15)
        self.info = ax.text(0.02, 0.98, "", transform=ax.transAxes, va="top", family="monospace", fontsize=8)
        self.anim = [self.ghost, self.trail, self.rods, self.m1, self.m2, self.info]
        for a in self.anim:
            a.set_animated(True)
        self.mpl_connect("draw_event", self._cache_bg)

    def _cache_bg(self, event=None):
        self._bg = self.copy_from_bbox(self.fig.bbox)
        for a in self.anim:
            self.fig.draw_artist(a)

    def set_result(self, res, other, R):
        self.me, self.other, self.trail_start = res, other, 0
        p, ic = res.p, res.ic
        self.ax.set_title(f"Pendulum {self.name}\nm₁={p.m1:g} m₂={p.m2:g} l₁={p.l1:g} l₂={p.l2:g} g={p.g:g}\n"
                          f"θ₁₀={math.degrees(ic.theta1):.6f}°  θ₂₀={math.degrees(ic.theta2):.4f}°",
                          fontsize=7, color=self.color)
        self.ax.set_xlim(-R, R); self.ax.set_ylim(-R, R)
        self._update(0.0)
        self.draw()

    def clear_trail(self, t):
        self.trail_start = min(int(t / (self.me.t[1] - self.me.t[0])), len(self.me.t) - 1)
        self.show_time(t)

    def _update(self, t):
        x1, y1, x2, y2 = positions(*angles_at(self.me, t), self.me.p)
        gx1, gy1, gx2, gy2 = positions(*angles_at(self.other, t), self.other.p)
        self.ghost.set_data([0, gx1, gx2], [0, gy1, gy2])
        self.rods.set_data([0, x1, x2], [0, y1, y2])
        self.m1.set_data([x1], [y1]); self.m2.set_data([x2], [y2])
        i = min(int(t / (self.me.t[1] - self.me.t[0])), len(self.me.t) - 1)
        X = self.me.positions()
        self.trail.set_data(np.append(X[2][self.trail_start:i + 1], x2), np.append(X[3][self.trail_start:i + 1], y2))
        self.info.set_text(f"t  = {t:6.2f} s\nm₁ = ({x1:+.3f}, {y1:+.3f})\nm₂ = ({x2:+.3f}, {y2:+.3f})")

    def show_time(self, t):
        if self.me is None:
            return
        self._update(t)
        if self._bg is None:
            self.draw_idle()
            return
        self.restore_region(self._bg)
        for a in self.anim:
            self.fig.draw_artist(a)
        self.blit(self.fig.bbox)


# =============================================================================
# E. TAMPILAN
# =============================================================================
def spin(lo, hi, val, dec=3, step=0.1, suffix=""):
    s = QDoubleSpinBox()
    s.setRange(lo, hi); s.setDecimals(dec); s.setSingleStep(step); s.setValue(val)
    if suffix:
        s.setSuffix(suffix)
    return s


class Editor(QGroupBox):
    """Input satu pendulum (sudut ditampilkan dalam derajat, dihitung dalam radian)."""
    def __init__(self, title, p, ic):
        super().__init__(title)
        self.m1, self.m2 = spin(0.001, 1000, p.m1, 3, 0.1, " kg"), spin(0.001, 1000, p.m2, 3, 0.1, " kg")
        self.l1, self.l2 = spin(0.001, 100, p.l1, 3, 0.1, " m"), spin(0.001, 100, p.l2, 3, 0.1, " m")
        self.g = spin(0.001, 100, p.g, 3, 0.01, " m/s²")
        self.th1, self.th2 = (spin(-3600, 3600, math.degrees(v), 8, 1.0, " °") for v in (ic.theta1, ic.theta2))
        self.w1, self.w2 = spin(-100, 100, ic.omega1, 4, 0.1, " rad/s"), spin(-100, 100, ic.omega2, 4, 0.1, " rad/s")
        form = QFormLayout(self)
        for lab, w in (("m₁", self.m1), ("m₂", self.m2), ("l₁", self.l1), ("l₂", self.l2), ("g", self.g),
                       ("θ₁(0)", self.th1), ("θ₂(0)", self.th2), ("ω₁(0)", self.w1), ("ω₂(0)", self.w2)):
            form.addRow(lab, w)

    def get(self):
        return (Params(self.m1.value(), self.m2.value(), self.l1.value(), self.l2.value(), self.g.value()),
                Initial(math.radians(self.th1.value()), math.radians(self.th2.value()),
                        self.w1.value(), self.w2.value()))

    def set(self, p, ic):
        for w, v in ((self.m1, p.m1), (self.m2, p.m2), (self.l1, p.l1), (self.l2, p.l2), (self.g, p.g),
                     (self.th1, math.degrees(ic.theta1)), (self.th2, math.degrees(ic.theta2)),
                     (self.w1, ic.omega1), (self.w2, ic.omega2)):
            w.setValue(v)


class Worker(QThread):
    """Perhitungan di thread terpisah agar jendela tidak membeku."""
    done = Signal(object, object)
    failed = Signal(str)

    def __init__(self, args):
        super().__init__()
        self.args = args

    def run(self):
        try:
            (pA, icA), (pB, icB), duration = self.args
            self.done.emit(simulate(pA, icA, duration), simulate(pB, icB, duration))
        except Exception as e:                      # noqa: BLE001
            self.failed.emit(str(e))


class GraphTab(QWidget):
    def __init__(self, builder):
        super().__init__()
        self.builder = builder
        self.fig = Figure(figsize=(9, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.fig)
        lay = QVBoxLayout(self)
        lay.addWidget(NavigationToolbar2QT(self.canvas, self))        # zoom, pan, simpan PNG
        lay.addWidget(self.canvas, 1)

    def update_graph(self, A, B):
        self.fig.clear()
        self.builder(self.fig, A, B)
        self.canvas.draw_idle()


class MainWindow(QMainWindow):
    ROWS = [("t (s)", "t"), ("θ₁ (°)", "th1"), ("θ₂ (°)", "th2"), ("ω₁ (rad/s)", "w1"), ("ω₂ (rad/s)", "w2"),
            ("α₁ (rad/s²)", "a1"), ("α₂ (rad/s²)", "a2"), ("x₁ (m)", "x1"), ("y₁ (m)", "y1"),
            ("x₂ (m)", "x2"), ("y₂ (m)", "y2")]

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Simulasi Pendulum Ganda: Dinamika Rotasi dan Butterfly Effect")
        self.resize(1500, 850)
        self.A = self.B = self.worker = None
        self.t_play, self.n_tick = 0.0, 0
        self.clock, self.timer = QElapsedTimer(), QTimer(self)
        self.timer.setTimerType(Qt.PreciseTimer); self.timer.setInterval(16)      # ~60 fps
        self.timer.timeout.connect(self.tick)

        # ---- kiri: input ----
        icA = Initial()
        icB = replace(icA, theta1=icA.theta1 + math.radians(0.1))
        self.edA, self.edB = Editor("Pendulum A", Params(), icA), Editor("Pendulum B", Params(), icB)
        self.eps = QComboBox(); self.eps.setEditable(True); self.eps.addItems(["0.001", "0.1", "0.5", "1.0"])
        self.eps.setCurrentText("0.1")
        b_eps = QPushButton("Set B = A, θ₁ + ε"); b_eps.clicked.connect(self.preset)
        self.duration = spin(0.5, 120, 12.0, 1, 1.0, " s")
        self.btn_apply = QPushButton("Apply / Hitung"); self.btn_apply.clicked.connect(self.run)
        box = QGroupBox("Pengaturan"); f = QFormLayout(box)
        f.addRow("ε pada θ₁ (derajat)", self.eps); f.addRow(b_eps); f.addRow("Durasi", self.duration)
        left = QWidget(); ll = QVBoxLayout(left)
        for w in (self.edA, self.edB, box, self.btn_apply):
            ll.addWidget(w)
        ll.addStretch(1)

        # ---- tengah: animasi + grafik ----
        self.cA, self.cB = PendulumCanvas("A", CA), PendulumCanvas("B", CB)
        split = QSplitter(Qt.Horizontal); split.addWidget(self.cA); split.addWidget(self.cB)
        self.btn = {n: QPushButton(n) for n in ("Start", "Pause", "Resume", "Reset", "Clear Trajectory")}
        self.btn["Start"].clicked.connect(self.start); self.btn["Pause"].clicked.connect(self.pause)
        self.btn["Resume"].clicked.connect(self.resume); self.btn["Reset"].clicked.connect(self.reset)
        self.btn["Clear Trajectory"].clicked.connect(lambda: (self.cA.clear_trail(self.t_play), self.cB.clear_trail(self.t_play)))
        self.speed = QComboBox()
        for s in (0.25, 0.5, 1.0, 2.0, 4.0):
            self.speed.addItem(f"{s:g}×", s)
        self.speed.setCurrentIndex(2)
        self.auto = QCheckBox("Tampilkan grafik saat selesai"); self.auto.setChecked(True)
        bar = QHBoxLayout()
        for n in ("Start", "Pause", "Resume", "Reset"):
            bar.addWidget(self.btn[n])
        bar.addStretch(1); bar.addWidget(self.auto); bar.addWidget(QLabel("Kecepatan:")); bar.addWidget(self.speed)
        bar.addWidget(self.btn["Clear Trajectory"])
        live = QWidget(); lv = QVBoxLayout(live); lv.addWidget(split, 1); lv.addLayout(bar)
        self.graphs = QTabWidget()
        self.tab_angle, self.tab_traj = GraphTab(plot_angles), GraphTab(plot_trajectory)
        self.graphs.addTab(self.tab_angle, "Angular Displacement"); self.graphs.addTab(self.tab_traj, "Trajectory")
        self.tabs = QTabWidget(); self.tabs.addTab(live, "Simulasi A | B"); self.tabs.addTab(self.graphs, "Grafik")

        # ---- kanan: angka live ----
        mon = QGroupBox("Live Monitoring"); g = QGridLayout(mon)
        for c, (txt, col) in enumerate((("Pendulum A", CA), ("Pendulum B", CB)), start=1):
            h = QLabel(f"<b>{txt}</b>"); h.setStyleSheet(f"color:{col}"); g.addWidget(h, 0, c)
        self.val = {"A": {}, "B": {}}
        for r, (name, key) in enumerate(self.ROWS, start=1):
            g.addWidget(QLabel(name), r, 0)
            for c, n in enumerate("AB", start=1):
                lab = QLabel("—"); g.addWidget(lab, r, c); self.val[n][key] = lab
        self.lbl_diff = QLabel("—")
        g.addWidget(QLabel("Δθ₁, Δθ₂ (B−A, °)"), len(self.ROWS) + 1, 0); g.addWidget(self.lbl_diff, len(self.ROWS) + 1, 1, 1, 2)
        right = QWidget(); rl = QVBoxLayout(right); rl.addWidget(mon); rl.addStretch(1)

        main = QSplitter(Qt.Horizontal)
        for w in (left, self.tabs, right):
            main.addWidget(w)
        main.setSizes([290, 900, 330]); main.setStretchFactor(1, 1)
        self.setCentralWidget(main)
        self.status = QLabel("Siap"); self.statusBar().addWidget(self.status)
        self.buttons_state()
        self.run()

    # ---- hitung ----
    def preset(self):
        try:
            eps = math.radians(float(self.eps.currentText()))
        except ValueError:
            return QMessageBox.warning(self, "ε tidak valid", "ε harus angka (derajat).")
        p, ic = self.edA.get()
        self.edB.set(p, replace(ic, theta1=ic.theta1 + eps))

    def run(self):
        if self.worker is not None and self.worker.isRunning():
            return
        self.btn_apply.setEnabled(False); self.status.setText("Menghitung…")
        self.worker = Worker((self.edA.get(), self.edB.get(), self.duration.value()))
        self.worker.done.connect(self.on_done); self.worker.failed.connect(self.on_failed)
        self.worker.finished.connect(lambda: self.btn_apply.setEnabled(True))
        self.worker.start()

    def on_failed(self, msg):
        self.status.setText("Error"); QMessageBox.critical(self, "Simulasi gagal", msg)

    def on_done(self, A, B):
        self.timer.stop(); self.A, self.B = A, B
        R = max(r.p.l1 + r.p.l2 for r in (A, B)) * 1.12
        self.cA.set_result(A, B, R); self.cB.set_result(B, A, R)
        self.tab_angle.update_graph(A, B); self.tab_traj.update_graph(A, B)
        self.goto(0.0, emit=True); self.buttons_state()
        self.status.setText(f"DOP853 | {len(A.t)} sampel | |Δθ₁(0)| = {abs(angle_diff(A.y[0, 0], B.y[0, 0])):.2e} rad"
                            f" | maks |Δθ₂| = {abs(angle_diff(A.y[1], B.y[1])).max():.2f} rad")

    # ---- pemutaran animasi (jam putar sendiri; Pause/Resume hanya menghentikan jam) ----
    def goto(self, t, emit):
        self.t_play = t
        self.cA.show_time(t); self.cB.show_time(t)
        if emit:
            self.show_numbers(min(int(t / (self.A.t[1] - self.A.t[0])), len(self.A.t) - 1))

    def start(self):
        if self.A is None:
            return
        self.cA.trail_start = self.cB.trail_start = 0
        self.goto(0.0, True); self.clock.restart(); self.timer.start(); self.buttons_state()

    def pause(self):
        self.timer.stop(); self.buttons_state()

    def resume(self):
        if self.A is not None and self.t_play < self.A.t[-1]:
            self.clock.restart(); self.timer.start(); self.buttons_state()

    def reset(self):
        self.timer.stop()
        if self.A is not None:
            self.cA.trail_start = self.cB.trail_start = 0
            self.goto(0.0, True)
        self.buttons_state()

    def tick(self):
        T = float(self.A.t[-1])
        t = min(self.t_play + self.clock.restart() / 1000.0 * self.speed.currentData(), T)
        self.n_tick += 1
        self.goto(t, emit=(self.n_tick % 3 == 0 or t >= T))
        if t >= T:
            self.timer.stop(); self.buttons_state()
            if self.auto.isChecked():
                self.tabs.setCurrentIndex(1)

    def buttons_state(self):
        has, run = self.A is not None, self.timer.isActive()
        at_end = has and self.t_play >= self.A.t[-1]
        self.btn["Start"].setEnabled(has); self.btn["Pause"].setEnabled(run)
        self.btn["Resume"].setEnabled(has and not run and self.t_play > 0 and not at_end)
        self.btn["Reset"].setEnabled(has); self.btn["Clear Trajectory"].setEnabled(has)

    def show_numbers(self, i):
        for n, r in (("A", self.A), ("B", self.B)):
            v, pos = self.val[n], r.positions()
            v["t"].setText(f"{r.t[i]:.2f}")
            v["th1"].setText(f"{math.degrees(r.y[0, i]):+.4f}"); v["th2"].setText(f"{math.degrees(r.y[1, i]):+.4f}")
            v["w1"].setText(f"{r.y[2, i]:+.4f}"); v["w2"].setText(f"{r.y[3, i]:+.4f}")
            v["a1"].setText(f"{r.alpha[0, i]:+.4f}"); v["a2"].setText(f"{r.alpha[1, i]:+.4f}")
            for k, arr in zip(("x1", "y1", "x2", "y2"), pos):
                v[k].setText(f"{arr[i]:+.4f}")
        d1 = math.degrees(angle_diff(self.A.y[0, i], self.B.y[0, i]))
        d2 = math.degrees(angle_diff(self.A.y[1, i], self.B.y[1, i]))
        self.lbl_diff.setText(f"{d1:+.3e}   {d2:+.3e}")

    def closeEvent(self, e):
        if self.worker is not None and self.worker.isRunning():
            self.worker.wait(5000)
        super().closeEvent(e)


# =============================================================================
# F. MENJALANKAN
# =============================================================================
if __name__ == "__main__":
    app = QApplication(sys.argv)
    win = MainWindow()
    win.show()
    sys.exit(app.exec())