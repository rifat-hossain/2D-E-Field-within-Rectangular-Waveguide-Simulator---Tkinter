# 2D-E-Field-within-Rectangular-Waveguide-Simulator---Tkinter
This application simulates the two-dimensional electric field distribution of a rectangular optical waveguide. Users can specify the waveguide geometry, refractive indices, wavelength, spatial coordinates, propagation position, and time through a Tkinter interface. Upon clicking Simulate, the application calculates the guided modes and updates the Matplotlib plot to visualize the resulting transverse electric field distribution.

## ⚠ Caution
This implementation calculates a two-dimensional scalar field-like distribution, not the complete vector electric field. The resulting one-dimensional electric field distributions are combined through an outer-product operation to generate a two-dimensional scalar field representation. The distinction matters when presenting the results as a rigorous electromagnetic simulation.

# Installation
Step 1: Download/Clone the repository

`gh repo clone rifat-hossain/2D-E-Field-within-Rectangular-Waveguide-Simulator---Tkinter`

Step 2: Install all the required libraries

`pip install -r requirements.txt`

Step 1: Run

`python rectangular_waveguide_tkinter.py`

# Screenshot
<img width="1019" height="710" alt="screenshot" src="https://github.com/user-attachments/assets/851a89fa-31d4-4e49-a212-586ab5a62e51" />

# Theory of Two-Dimensional Electric Field Distribution in a Rectangular Optical Waveguide

## 1. Introduction

In integrated photonics, optical waveguides are fundamental structures used to confine and guide electromagnetic waves along a predefined direction. A rectangular optical waveguide consists of a high-refractive-index core surrounded by a lower-refractive-index cladding. Due to the refractive-index contrast, light propagating through the core experiences total internal reflection, allowing the optical field to remain confined within the waveguide.

The electromagnetic field distribution inside an optical waveguide is governed by Maxwell's equations and the corresponding wave equation. Depending on the waveguide dimensions, operating wavelength, and refractive-index contrast, multiple guided modes can exist simultaneously.

This analysis considers the two-dimensional electric field distribution of a rectangular waveguide by calculating the guided modes independently along its transverse \(x\)- and \(y\)-directions and combining their field distributions to obtain a two-dimensional spatial representation.

## 2. Rectangular Waveguide Geometry

Consider a symmetric rectangular optical waveguide with the following parameters:

- Core refractive index: \(n_{\mathrm{core}}\)
- Cladding refractive index: \(n_{\mathrm{clad}}\)
- Operating wavelength: \(\lambda\)
- Waveguide width: \(W\)
- Waveguide height: \(H\)

The waveguide is assumed to support light propagation along the \(z\)-axis, while the electric field distribution is evaluated across the transverse \(xy\)-plane.

The half-width and half-height of the core are defined as

$$
a=\frac{W}{2}
$$

$$
b=\frac{H}{2}
$$

The free-space propagation constant is

$$
k_0=\frac{2\pi}{\lambda}
$$

The core region is characterized by a higher refractive index than the surrounding cladding:

$$
n_{\mathrm{core}}>n_{\mathrm{clad}}
$$

This refractive-index contrast provides the necessary condition for optical confinement through total internal reflection.

## 3. Normalized Frequency and Mode Analysis

The number of supported guided modes depends on the waveguide dimensions, operating wavelength, and refractive-index contrast.

To determine the guided modes, normalized frequency parameters are calculated independently along the two transverse directions.

For the \(x\)-direction:

$$
V_x=k_0a\sqrt{n_{\mathrm{core}}^2-n_{\mathrm{clad}}^2}
$$

Similarly, for the \(y\)-direction:

$$
V_y=k_0b\sqrt{n_{\mathrm{core}}^2-n_{\mathrm{clad}}^2}
$$

These parameters determine the possible modal solutions along their respective transverse directions.

A larger normalized frequency generally indicates that more guided modes can be supported.

### 3.1 Dispersion Equations

For a symmetric slab waveguide, the guided modes can be classified into even and odd modes according to the symmetry of their transverse electric field distributions.

The transverse normalized propagation parameter \(u\) satisfies the following characteristic equations.

**Even modes:**

$$
u\tan(u)=\sqrt{V^2-u^2}
$$

**Odd modes:**

$$
-u\cot(u)=\sqrt{V^2-u^2}
$$

Here, \(V\) represents either \(V_x\) or \(V_y\), depending on the direction being analyzed.

The admissible solutions satisfy

$$
0<u<V
$$

The roots of these transcendental equations determine the supported guided modes.

Since analytical solutions are generally unavailable, a numerical root-finding technique is employed. In this calculation, Brent's method is used to identify the roots within their respective even- and odd-mode intervals.

The resulting roots represent the transverse modal eigenvalues.

### 3.2 Modal Classification

The field distributions corresponding to the calculated eigenvalues are classified as:

- **Even modes:** Symmetric field distributions about the transverse coordinate origin.
- **Odd modes:** Antisymmetric field distributions about the transverse coordinate origin.

Each mode has a distinct transverse field profile and propagation constant.

## 4. Propagation Constant and Transverse Confinement

After determining the modal eigenvalues, the propagation characteristics of each mode can be calculated.

For a mode propagating along the \(z\)-direction, the longitudinal propagation constant is given by

$$
\beta_x=k_0\sqrt{
n_{\mathrm{core}}^2-
\left(\frac{u_x}{k_0a}\right)^2
}
$$

for modes calculated along the \(x\)-direction.

Similarly,

$$
\beta_y=k_0\sqrt{
n_{\mathrm{core}}^2-
\left(\frac{u_y}{k_0b}\right)^2
}
$$

for modes calculated along the \(y\)-direction.

The transverse propagation parameters are

$$
k_x=\frac{u_x}{a}
$$

$$
k_y=\frac{u_y}{b}
$$

The corresponding evanescent decay constants in the cladding are

$$
\alpha_x=
\sqrt{(k_0n_{\mathrm{core}})^2-\beta_x^2}
$$

$$
\alpha_y=
\sqrt{(k_0n_{\mathrm{core}})^2-\beta_y^2}
$$

These decay constants describe the exponential reduction of the electric field outside the core region.

A larger decay constant indicates stronger spatial confinement near the core-cladding interface.

## 5. Transverse Electric Field Distribution

The transverse electric field distributions are calculated independently along the \(x\)- and \(y\)-directions.

The field profile consists of two distinct regions:

1. The core region, where the field exhibits sinusoidal variation.
2. The cladding region, where the field decays exponentially.

### 5.1 Electric Field Distribution Along the X-Axis

For an even mode, the transverse electric field profile is expressed as

$$
E_{x,m}(x)=
\begin{cases}
\cos(k_xx), & |x|\leq a\\
\cos(u_x)e^{-\alpha_x(|x|-a)}, & |x|>a
\end{cases}
$$

For an odd mode:

$$
E_{x,m}(x)=
\begin{cases}
\sin(k_xx), & |x|\leq a\\
\operatorname{sgn}(x)\sin(u_x)
e^{-\alpha_x(|x|-a)}, & |x|>a
\end{cases}
$$

Here, \(m\) represents the mode index.

The total field distribution along the \(x\)-direction is obtained through the superposition of all supported modes:

$$
E_x(x,z,t)=
\sum_{m=1}^{M_x}
E_{x,m}(x)
\sin(\beta_{x,m}z-\omega t)
$$

### 5.2 Electric Field Distribution Along the Y-Axis

Following the same approach, the even-mode field distribution along the \(y\)-direction is

$$
E_{y,n}(y)=
\begin{cases}
\cos(k_yy), & |y|\leq b\\
\cos(u_y)e^{-\alpha_y(|y|-b)}, & |y|>b
\end{cases}
$$

For an odd mode:

$$
E_{y,n}(y)=
\begin{cases}
\sin(k_yy), & |y|\leq b\\
\operatorname{sgn}(y)\sin(u_y)
e^{-\alpha_y(|y|-b)}, & |y|>b
\end{cases}
$$

The total field distribution along the \(y\)-direction is

$$
E_y(y,z,t)=
\sum_{n=1}^{M_y}
E_{y,n}(y)
\sin(\beta_{y,n}z-\omega t)
$$

where \(M_y\) represents the number of supported modes along the \(y\)-direction.

## 6. Construction of the Two-Dimensional Electric Field Distribution

Once the electric field distributions along the two transverse directions have been calculated, they can be combined to construct a two-dimensional spatial field representation.

Let the discretized transverse field distributions be represented by two one-dimensional arrays:

$$
\mathbf{E}_x=
\begin{bmatrix}
E_x(x_1)&E_x(x_2)&\cdots&E_x(x_N)
\end{bmatrix}
$$

$$
\mathbf{E}_y=
\begin{bmatrix}
E_y(y_1)&E_y(y_2)&\cdots&E_y(y_M)
\end{bmatrix}
$$

The two-dimensional field matrix is constructed using the outer product:

$$
\boxed{
\mathbf{E}_{2D}=
\mathbf{E}_y^{T}\otimes\mathbf{E}_x
}
$$

More explicitly,

$$
E_{2D}(x_i,y_j)=E_y(y_j)E_x(x_i)
$$

This operation generates a two-dimensional matrix in which each element represents the combined transverse field contribution at a particular coordinate pair \((x_i,y_j)\).

The resulting matrix can be used to visualize the spatial distribution of the electric field across the waveguide cross-section.

### 6.1 Physical Interpretation

The outer product constructs a separable two-dimensional scalar field from two independent one-dimensional field profiles.

It is particularly useful when the transverse modal distribution can be approximated as the product of independently calculated solutions along the two transverse directions.

<box border radius="lg" padding={3} gap={2}>
  **Conceptual representation of the field construction**

  <grid columns={2} gap={2}>
    <grid-item>
      <AsyncImage query="optical waveguide one dimensional transverse electric field mode profile cosine evanescent decay plot" aspectRatio="5:4" width="100%" fit="contain"/>
      <text weight="medium" textAlign="center" size="sm">X-direction field</text>
    </grid-item>
    <grid-item>
      <AsyncImage query="optical waveguide transverse mode electric field profile y direction plot" aspectRatio="5:4" width="100%" fit="contain"/>
      <text weight="medium" textAlign="center" size="sm">Y-direction field</text>
    </grid-item>
  </grid>
  <box align="center" gap={1}>
    <icon name="arrow-down" color="secondary" size="lg"/>
    **Outer product**
    <icon name="arrow-down" color="secondary" size="lg"/>
  </box>
  <AsyncImage query="rectangular optical waveguide two dimensional transverse electric field intensity mode distribution false color heatmap" aspectRatio="16:9" width="100%" fit="contain"/>
  <text textAlign="center" weight="medium" size="sm">Two-dimensional transverse field representation</text>
  <caption>Conceptual illustration of separable field construction, not numerical output from the uploaded program.</caption>
</box>

## 7. Temporal and Longitudinal Field Dependence

The electric field is not only dependent on the transverse spatial coordinates but also varies with propagation distance and time.

The angular frequency is

$$
\omega=2\pi f=\frac{2\pi c}{\lambda}
$$

where \(c\) is the speed of light in vacuum.

The phase term associated with each mode is

$$
\phi_m=\beta_m z-\omega t
$$

Therefore, the instantaneous field distribution depends on both the propagation position \(z\) and observation time \(t\).

The computational model evaluates the field at a specified longitudinal position and time. By varying these parameters, different instantaneous field distributions can be obtained.
