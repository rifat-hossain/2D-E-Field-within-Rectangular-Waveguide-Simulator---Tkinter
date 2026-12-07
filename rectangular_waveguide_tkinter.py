import tkinter as tk
from tkinter import ttk, messagebox

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from scipy.optimize import brentq
from scipy.constants import c


def calculate_field(x, y, n_core, n_clad, width, height, wavelength, pos_z, time):
    """Return the separable 2D scalar field used in the original calculation."""
    if n_core <= n_clad:
        raise ValueError("n_core must be greater than n_clad.")
    if min(width, height, wavelength) <= 0:
        raise ValueError("Width, height, and wavelength must be positive.")

    a = width / 2
    b = height / 2
    k0 = 2 * np.pi / wavelength
    va = k0 * a * np.sqrt(n_core**2 - n_clad**2)
    vb = k0 * b * np.sqrt(n_core**2 - n_clad**2)

    def find_roots(V):
        roots = []
        eps = 1e-7

        def even_eq(u):
            return u * np.tan(u) - np.sqrt(max(V**2 - u**2, 0.0))

        def odd_eq(u):
            return -u / np.tan(u) - np.sqrt(max(V**2 - u**2, 0.0))

        for m in range(int(V / np.pi) + 2):
            intervals = [
                ("Even", m * np.pi + eps,
                 min(m * np.pi + np.pi / 2 - eps, V - eps), even_eq),
                ("Odd", m * np.pi + np.pi / 2 + eps,
                 min((m + 1) * np.pi - eps, V - eps), odd_eq),
            ]
            for mode, left, right, equation in intervals:
                if left < right:
                    try:
                        root = brentq(equation, left, right)
                        roots.append((mode, root))
                    except ValueError:
                        pass
        return roots

    roots_x = find_roots(va)
    roots_y = find_roots(vb)

    ex = np.zeros_like(x, dtype=float)
    ey = np.zeros_like(y, dtype=float)
    omega = 2 * np.pi * c / wavelength

    for mode, u in roots_x:
        kx = u / a
        beta = k0 * np.sqrt(n_core**2 - (u / (k0 * a))**2)
        # Retains the cladding-decay expression from the supplied model.
        alpha = np.sqrt(max((k0 * n_core)**2 - beta**2, 0.0))

        if mode == "Even":
            profile = np.where(
                np.abs(x) <= a,
                np.cos(kx * x),
                np.cos(u) * np.exp(-alpha * (np.abs(x) - a)),
            )
        else:
            profile = np.where(
                np.abs(x) <= a,
                np.sin(kx * x),
                np.sign(x) * np.sin(u) *
                np.exp(-alpha * (np.abs(x) - a)),
            )
        ex += profile * np.sin(beta * pos_z - omega * time)

    for mode, u in roots_y:
        ky = u / b
        beta = k0 * np.sqrt(n_core**2 - (u / (k0 * b))**2)
        alpha = np.sqrt(max((k0 * n_core)**2 - beta**2, 0.0))

        if mode == "Even":
            profile = np.where(
                np.abs(y) <= b,
                np.cos(ky * y),
                np.cos(u) * np.exp(-alpha * (np.abs(y) - b)),
            )
        else:
            profile = np.where(
                np.abs(y) <= b,
                np.sin(ky * y),
                np.sign(y) * np.sin(u) *
                np.exp(-alpha * (np.abs(y) - b)),
            )
        ey += profile * np.sin(beta * pos_z - omega * time)

    return np.outer(ey, ex), len(roots_x), len(roots_y)


class WaveguideApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Rectangular Waveguide - 2D Electric Field")
        self.root.geometry("1200x760")
        self.root.minsize(950, 620)

        self.entries = {}
        self._build_layout()
        self.simulate()

    def _build_layout(self):
        main = ttk.Frame(self.root, padding=10)
        main.pack(fill=tk.BOTH, expand=True)

        # Two-column layout: plot on the left, controls on the right.
        main.columnconfigure(0, weight=3)
        main.columnconfigure(1, weight=1)
        main.rowconfigure(0, weight=1)

        plot_frame = ttk.LabelFrame(main, text="2D Electric Field Distribution", padding=8)
        plot_frame.grid(row=0, column=0, sticky="nsew", padx=(0, 10))
        plot_frame.rowconfigure(0, weight=1)
        plot_frame.columnconfigure(0, weight=1)

        self.fig, self.ax = plt.subplots(figsize=(7.5, 6))
        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")

        controls = ttk.LabelFrame(main, text="Simulation Parameters", padding=12)
        controls.grid(row=0, column=1, sticky="nsew")
        controls.columnconfigure(1, weight=1)

        # x and y are specified as ranges and sample counts.
        fields = [
            ("x min (µm)", "x_min", "-1.5"),
            ("x max (µm)", "x_max", "1.5"),
            ("x points", "x_points", "301"),
            ("y min (µm)", "y_min", "-1.5"),
            ("y max (µm)", "y_max", "1.5"),
            ("y points", "y_points", "301"),
            ("n_core", "n_core", "3.45"),
            ("n_clad", "n_clad", "1.45"),
            ("width (µm)", "width", "0.75"),
            ("height (µm)", "height", "0.5"),
            ("wavelength (µm)", "wavelength", "1.55"),
            ("pos_z (µm)", "pos_z", "4.0"),
            ("time (fs)", "time", "10.0"),
        ]

        row = 0
        for label, key, default in fields:
            ttk.Label(controls, text=label).grid(
                row=row, column=0, sticky="w", padx=(0, 8), pady=5
            )
            entry = ttk.Entry(controls, width=14)
            entry.insert(0, default)
            entry.grid(row=row, column=1, sticky="ew", pady=5)
            self.entries[key] = entry
            row += 1

        ttk.Separator(controls).grid(
            row=row, column=0, columnspan=2, sticky="ew", pady=12
        )
        row += 1

        simulate_btn = ttk.Button(
            controls, text="Simulate", command=self.simulate
        )
        simulate_btn.grid(row=row, column=0, columnspan=2, sticky="ew", ipady=6)
        row += 1

        self.status = tk.StringVar(value="Ready")
        ttk.Label(
            controls, textvariable=self.status, wraplength=230,
            foreground="#245a83"
        ).grid(row=row, column=0, columnspan=2, sticky="w", pady=(12, 0))

        ttk.Label(
            controls,
            text="x and y define the plotted coordinate ranges. "
                 "Spatial values are entered in µm; time is entered in fs.",
            wraplength=230,
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", pady=(12, 0))

    def _read_parameters(self):
        p = {key: float(entry.get().strip())
             for key, entry in self.entries.items()
             if key not in ("x_points", "y_points")}

        p["x_points"] = int(self.entries["x_points"].get().strip())
        p["y_points"] = int(self.entries["y_points"].get().strip())

        if p["x_points"] < 2 or p["y_points"] < 2:
            raise ValueError("x points and y points must both be at least 2.")
        if p["x_max"] <= p["x_min"] or p["y_max"] <= p["y_min"]:
            raise ValueError("Each maximum coordinate must exceed its minimum.")
        if p["n_core"] <= p["n_clad"]:
            raise ValueError("n_core must be greater than n_clad.")
        if min(p["width"], p["height"], p["wavelength"]) <= 0:
            raise ValueError("Width, height, and wavelength must be positive.")
        return p

    def simulate(self):
        try:
            p = self._read_parameters()

            # Convert micrometres to metres and femtoseconds to seconds.
            x = np.linspace(p["x_min"], p["x_max"], p["x_points"]) * 1e-6
            y = np.linspace(p["y_min"], p["y_max"], p["y_points"]) * 1e-6
            width = p["width"] * 1e-6
            height = p["height"] * 1e-6
            wavelength = p["wavelength"] * 1e-6
            pos_z = p["pos_z"] * 1e-6
            time = p["time"] * 1e-15

            field, modes_x, modes_y = calculate_field(
                x, y, p["n_core"], p["n_clad"],
                width, height, wavelength, pos_z, time
            )

            self.ax.clear()
            extent = [
                p["x_min"], p["x_max"],
                p["y_min"], p["y_max"]
            ]
            image = self.ax.imshow(
                field,
                extent=extent,
                origin="lower",
                aspect="equal",
                cmap="RdBu_r",
                interpolation="bilinear",
            )
            self.ax.set_xlabel("x (µm)")
            self.ax.set_ylabel("y (µm)")
            self.ax.set_title("Instantaneous scalar electric-field representation")
            # self.fig.colorbar(image, ax=self.ax, label="Relative field (a.u.)")
            self.ax.axvline(-p["width"]/2, linestyle="--")
            self.ax.axvline(p["width"]/2, linestyle="--")
            self.ax.axhline(-p["height"]/2, linestyle="--")
            self.ax.axhline(p["height"]/2, linestyle="--")
            self.fig.tight_layout()
            self.canvas.draw()

            self.status.set(
                f"Simulation complete\n"
                f"Modes found: x = {modes_x}, y = {modes_y}\n"
                f"Grid: {p['x_points']} × {p['y_points']}"
            )
        except Exception as exc:
            messagebox.showerror("Simulation error", str(exc))
            self.status.set("Simulation failed. Check the input values.")


if __name__ == "__main__":
    root = tk.Tk()
    app = WaveguideApp(root)
    root.mainloop()
