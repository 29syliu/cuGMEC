# cuGMEC

<p align="center">
  <b>cuGMEC: A High-Performance Code for Gyrokinetic-MHD Hybrid Simulation on GPUs with CUDA C++</b>
</p>

<p align="center">
  <a href="https://doi.org/10.1016/j.cpc.2026.110249"><img src="https://img.shields.io/badge/CPC-10.1016%2Fj.cpc.2026.110249-blue" alt="CPC DOI"></a>
  <img src="https://img.shields.io/badge/CUDA-76B900?style=flat&logo=nvidia&logoColor=white" alt="CUDA">
  <img src="https://img.shields.io/badge/C++-00599C?style=flat&logo=cplusplus&logoColor=white" alt="C++">
  <img src="https://img.shields.io/badge/License-GPLv3-blue" alt="GPLv3">
  <img src="https://img.shields.io/badge/Version-1.28.2611-76B900" alt="Version 1.28.2611">
</p>

<p align="center">
  <img src="docs/images/NCSX_RBM.png" alt="NCSX visualization" width="640">
</p>

---

## 📌 Overview

**cuGMEC** is the fully reconstructed GPU version of the **GMEC** (*Gyrokinetic-MHD Energetic-particle Code*) family:

* **P. Y. Jiang, Z. Y. Liu, S. Y. Liu, J. Bao, and G. Y. Fu**<br>
  *Development of a gyrokinetic-MHD energetic particle simulation code. I. MHD version*<br>
  Physics of Plasmas 31, 073904 (2024)<br>
  DOI: [10.1063/5.0203252](https://doi.org/10.1063/5.0203252)

* **Z. Y. Liu, P. Y. Jiang, S. Y. Liu, L. L. Zhang, and G. Y. Fu**<br>
  *Development of a gyrokinetic-MHD energetic particle simulation code. II. Linear simulations of Alfvén eigenmodes driven by energetic particles*<br>
  Physics of Plasmas 31, 073905 (2024)<br>
  DOI: [10.1063/5.0206762](https://doi.org/10.1063/5.0206762)

* **S. Y. Liu, P. Y. Jiang, and G. Y. Fu**<br>
  *cuGMEC: A High-Performance Code for Gyrokinetic-MHD Hybrid Simulation on GPUs with CUDA C++*<br>
  Computer Physics Communications 327, 110249 (2026)<br>
  DOI: [10.1016/j.cpc.2026.110249](https://doi.org/10.1016/j.cpc.2026.110249)

A [NVIDIA Technical Blog post](https://developer.nvidia.cn/blog/accelerating-fusion-plasma-gyrokinetic-simulations/) uses Nsight Systems and Nsight Compute to provide an in-depth analysis of the performance improvements from cuGMEC's GPU optimizations.

---

## 🧲 Physical Model

cuGMEC solves a nonlinear gyrokinetic-MHD hybrid model with fluid electrons and gyrokinetic ions, including both thermal ions and energetic particles.

The code can be used to study energetic-particle-driven Alfvén eigenmodes, such as TAE, RSAE, and BAE. It can also be applied to drift-wave and electromagnetic microinstabilities, such as ITG and KBM.

For details, please refer to our CPC paper.

### MHD Component

The MHD component includes:

* Gyrokinetic vorticity equation
* Gyrokinetic Poisson equation
* Parallel Ampère’s law
* Parallel Ohm’s law
* Electron continuity equation
* Electron isothermal condition

### PIC Component

Thermal ions and energetic particles are modeled gyrokinetically and advanced using the delta-f particle-in-cell method. PIC-computed pressures enter the gyrokinetic vorticity equation through the pressure-curvature term.

---

## 🧮 Numerical Methods

cuGMEC uses:

* Shifted metric coordinates
* Delta-f method for particle simulation
* Five-point central finite-difference scheme for spatial discretization
* Fourth-order Runge-Kutta method for time integration

For details, please refer to our CPC paper.

---

## ⚡ Performance

The performance reported in our CPC paper no longer represents cuGMEC's best performance, as both the MHD and PIC components have since been optimized. The updated single-GPU speed tests below are based on the ITPA TAE benchmark case, using a 256x64x16 grid and dt = 0.025 Alfvén time (major radius divided by Alfvén velocity). The MHD component uses double precision; the PIC component uses 400 keV fast ions with a maximum velocity of about 1.2 times the Alfvén velocity and is tested in both double and float precision (particle deposition is performed in double precision in both cases). GYRO denotes the number of gyro-average points, and P/G denotes the average number of particles per grid.

Click the triangle below for results.

<details>
  <summary>NVIDIA GeForce RTX 5090</summary>

<p style="margin-top: 16px; margin-bottom: 2px;">The MHD per-step time is 9.93 ms. The PIC per-step times are shown in the table.</p>

<table border="0" cellspacing="0" cellpadding="0" bgcolor="#ffffff" style="background-color: #ffffff; border: none; border-collapse: collapse;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff; border: none;">
    <td valign="top" bgcolor="#ffffff" style="background-color: #ffffff; border: none; padding-right: 36px;">
<table bgcolor="#ffffff" style="background-color: #ffffff;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td colspan="4" align="center" bgcolor="#ffffff" style="background-color: #ffffff;">double</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" width="82" height="42" bgcolor="#ffffff" style="background-color: #ffffff; width: 82px; min-width: 82px; max-width: 82px; height: 42px; padding: 0; line-height: 0;">
      <svg width="82" height="42" viewBox="0 0 82 42" xmlns="http://www.w3.org/2000/svg" style="display:block;">
        <line x1="0" y1="0" x2="74" y2="42" stroke="#d0d7de" stroke-width="1"/>
        <text x="74" y="17" text-anchor="end" font-size="13">GYRO</text>
        <text x="16" y="37" text-anchor="start" font-size="13">P/G</text>
      </svg>
    </td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">0</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">4</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">8</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">64</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">37.4 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">121 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">208 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">128</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">72.8 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">234 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">402 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">256</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">144 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">460 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">792 ms</td>
  </tr>
</table>
    </td>
    <td valign="top" bgcolor="#ffffff" style="background-color: #ffffff; border: none; padding-left: 0px;">
<table bgcolor="#ffffff" style="background-color: #ffffff;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td colspan="4" align="center" bgcolor="#ffffff" style="background-color: #ffffff;">float</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" width="82" height="42" bgcolor="#ffffff" style="background-color: #ffffff; width: 82px; min-width: 82px; max-width: 82px; height: 42px; padding: 0; line-height: 0;">
      <svg width="82" height="42" viewBox="0 0 82 42" xmlns="http://www.w3.org/2000/svg" style="display:block;">
        <line x1="0" y1="0" x2="74" y2="42" stroke="#d0d7de" stroke-width="1"/>
        <text x="74" y="17" text-anchor="end" font-size="13">GYRO</text>
        <text x="16" y="37" text-anchor="start" font-size="13">P/G</text>
      </svg>
    </td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">0</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">4</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">8</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">64</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">1.14 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">6.32 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">12.3 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">128</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">3.07 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">12.9 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">24.3 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">256</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">6.83 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">26.6 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">50.4 ms</td>
  </tr>
</table>
    </td>
  </tr>
</table>

</details>

<details>
  <summary>NVIDIA A800-SXM4-80GB</summary>

<p style="margin-top: 16px; margin-bottom: 2px;">The MHD per-step time is 14.1 ms. The PIC per-step times are shown in the table.</p>

<table border="0" cellspacing="0" cellpadding="0" bgcolor="#ffffff" style="background-color: #ffffff; border: none; border-collapse: collapse;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff; border: none;">
    <td valign="top" bgcolor="#ffffff" style="background-color: #ffffff; border: none; padding-right: 36px;">
<table bgcolor="#ffffff" style="background-color: #ffffff;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td colspan="4" align="center" bgcolor="#ffffff" style="background-color: #ffffff;">double</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" width="82" height="42" bgcolor="#ffffff" style="background-color: #ffffff; width: 82px; min-width: 82px; max-width: 82px; height: 42px; padding: 0; line-height: 0;">
      <svg width="82" height="42" viewBox="0 0 82 42" xmlns="http://www.w3.org/2000/svg" style="display:block;">
        <line x1="0" y1="0" x2="74" y2="42" stroke="#d0d7de" stroke-width="1"/>
        <text x="74" y="17" text-anchor="end" font-size="13">GYRO</text>
        <text x="16" y="37" text-anchor="start" font-size="13">P/G</text>
      </svg>
    </td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">0</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">4</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">8</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">64</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">12.5 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">42.9 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">75.3 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">128</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">24.3 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">84.5 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">148 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">256</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">48.1 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">166 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">291 ms</td>
  </tr>
</table>
    </td>
    <td valign="top" bgcolor="#ffffff" style="background-color: #ffffff; border: none; padding-left: 0px;">
<table bgcolor="#ffffff" style="background-color: #ffffff;">
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td colspan="4" align="center" bgcolor="#ffffff" style="background-color: #ffffff;">float</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" width="82" height="42" bgcolor="#ffffff" style="background-color: #ffffff; width: 82px; min-width: 82px; max-width: 82px; height: 42px; padding: 0; line-height: 0;">
      <svg width="82" height="42" viewBox="0 0 82 42" xmlns="http://www.w3.org/2000/svg" style="display:block;">
        <line x1="0" y1="0" x2="74" y2="42" stroke="#d0d7de" stroke-width="1"/>
        <text x="74" y="17" text-anchor="end" font-size="13">GYRO</text>
        <text x="16" y="37" text-anchor="start" font-size="13">P/G</text>
      </svg>
    </td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">0</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">4</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">8</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">64</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">6.43 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">22.2 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">37.5 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">128</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">12.5 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">43.5 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">75.7 ms</td>
  </tr>
  <tr bgcolor="#ffffff" style="background-color: #ffffff;">
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">256</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">24.1 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">84.9 ms</td>
    <td align="center" bgcolor="#ffffff" style="background-color: #ffffff;">153 ms</td>
  </tr>
</table>
    </td>
  </tr>
</table>

</details>

The total runtime of a simulation can be estimated as (MHD per-step time + PIC per-step time) × the total number of time steps. For other numerical parameters or multi-GPU runs, the runtime can be estimated by simple scaling.

For example, an ITER steady-state full-torus case up to toroidal mode number 36 uses a 384x32x576 grid (about 7.1 million points), P/G = 240 (about 5.1 billion particles across three ion species), GYRO = 4, dt = 0.025 Alfvén time, 20,000 steps, double-precision MHD, and float-precision PIC. Using only linear scaling from the tables above gives 4.7 hours on 8 NVIDIA A800-SXM4-80GB GPUs.

---

## 💻 How to Use

A typical cuGMEC workflow is:

1. Compute the tokamak equilibrium with [scripts/equilibrium/compute2D_0170.ipynb](scripts/equilibrium/compute2D_0170.ipynb), and export it with [scripts/equilibrium/output2D_0170.ipynb](scripts/equilibrium/output2D_0170.ipynb).
2. Generate the cuGMEC input files with [scripts/preprocess/generateInput2D.m](scripts/preprocess/generateInput2D.m). If phase-space diagnostics are needed, also run [scripts/preprocess/generatePhaseSpaceMapping2D.m](scripts/preprocess/generatePhaseSpaceMapping2D.m).
3. Configure [src/cuGMEC_param.h](src/cuGMEC_param.h) according to [docs/en-US/parameters.md](docs/en-US/parameters.md).
4. Configure the repository-root [Makefile](Makefile) for the target environment according to [docs/en-US/environment.md](docs/en-US/environment.md), and then compile cuGMEC.
5. Run the simulation locally or submit it to a computing cluster.
6. Visualize the simulation output with [scripts/postprocess/visualizeMHD.m](scripts/postprocess/visualizeMHD.m) and [scripts/postprocess/visualizePIC.m](scripts/postprocess/visualizePIC.m).

---

## 🚀 Future Work

Part of our effort is going into extending cuGMEC to support non-axisymmetric devices, such as stellarators.<br>
Other future directions remain open.

---

## 📄 License

cuGMEC is released under the **GNU General Public License v3.0**.

---

## ✉️ Contact

Using cuGMEC generally requires nontrivial preprocessing and postprocessing, including equilibrium preparation, metric conversion, input-file generation, and output analysis. If you are interested in using cuGMEC, it is strongly recommended to contact the developer first.

For questions, suggestions, or collaboration, please contact:

* [s.y.liu@zju.edu.cn](mailto:s.y.liu@zju.edu.cn)
* [29.sy.liu@gmail.com](mailto:29.sy.liu@gmail.com)

---
