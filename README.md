<div align="center">

# 🌊 Wave Imaging

### From waves to echoes. From echoes to hidden structures.

**What if we could see inside an object without ever looking inside it?**

Send acoustic waves. Observe how they scatter. Use the echoes to reconstruct what lies beneath.

<img src="docs/assets/wave-propagation.gif" width="85%" alt="Animated acoustic wave propagation"/>

**2D Acoustic Scattering · Inverse Imaging · Scientific Computing**

Python · NumPy · SciPy · Matplotlib

</div>

---

# 01. The idea

Imagine sending sound waves towards an object.

Some waves pass around it. Some scatter in different directions. Others interact with structures inside the material.

What reaches our sensors is not the object itself. It is information about the object, carried by the scattered waves.

**Can we work backwards and recover the hidden structure?**

That is the question this project explores.

<div align="center">
<img src="docs/assets/wave-fields.png" width="90%" alt="Visualisation of acoustic wave fields"/>
</div>

There are two sides to this problem:

| Forward problem | Inverse problem |
|:---:|:---:|
| We know the object. | We don't know the object. |
| Predict the waves it produces. | Use measured waves to recover it. |
| Object → Measurements | Measurements → Object |

The forward problem asks what happens.

The inverse problem asks what happened.

---

# 02. First, let's understand waves

Before trying to reconstruct anything, we need to understand how waves behave.

A wave travels through space, carrying energy. Its behaviour depends on its frequency, wavelength, direction and the medium it travels through.

### Watch a wave propagate

<div align="center">
<img src="docs/assets/wave-propagation.gif" width="85%" alt="Wave propagation animation"/>
</div>

Two important quantities describe a wave:

- **Frequency (\(f\)):** How many oscillations occur per second.
- **Wavelength (\(\lambda\)):** The distance between two consecutive peaks.

They are related by:

$$
\boxed{c=f\lambda}
$$

Here:

- \(c\) = wave speed
- \(f\) = frequency
- \(\lambda\) = wavelength

In this project, we work with two-dimensional acoustic waves.

The mathematical foundation is the **Helmholtz equation**:

$$
\boxed{\Delta u+k^2u=0}
$$

Don't worry about the notation yet:

- \(u\) describes the acoustic wave field.
- \(\Delta\) is the Laplacian, which describes spatial variation.
- \(k\) is the wavenumber, related to wavelength by \(k=2\pi/\lambda\).

This equation describes how a time-harmonic wave behaves in a homogeneous medium without sources.

---

# 03. What happens when a wave hits an obstacle?

Now let's introduce an obstacle.

A wave that would otherwise travel freely is disturbed by the boundary. The resulting field contains both the incoming wave and the scattered wave.

<div align="center">
<img src="docs/assets/circle-diffraction.gif" width="85%" alt="Animated diffraction around a circular obstacle"/>
</div>

The total field is:

$$
u=u^{\mathrm{inc}}+u^{\mathrm{sc}}
$$

In plain English:

- \(u^{\mathrm{inc}}\): The wave we originally sent.
- \(u^{\mathrm{sc}}\): The wave produced by the obstacle.
- \(u\): Everything we observe together.

We investigate two idealised boundary conditions:

**Sound-soft boundary**

The acoustic pressure is zero at the obstacle boundary.

**Sound-hard boundary**

The normal derivative of the acoustic field is zero at the boundary.

<div align="center">
<img src="docs/assets/circle-scattering.png" width="90%" alt="Circular obstacle scattering results"/>
</div>

We use a **Fourier–Bessel (Mie-series) formulation** to calculate the scattering from circular obstacles.

This gives us a reference solution against which numerical methods can be checked.

---

# 04. What if the object is not empty inside?

A real material is not necessarily homogeneous.

Different regions can have different acoustic properties. Waves interact with these variations as they travel through the material.

For this experiment, we construct a synthetic phantom containing multiple regions of different acoustic contrast.

<div align="center">
<img src="docs/assets/tissue-wave.gif" width="85%" alt="Acoustic waves propagating through a heterogeneous phantom"/>
</div>

The important question now becomes:

**Can we accurately model all the interactions inside this material?**

We investigate two approaches.

### Approach A — Born approximation

The Born approximation assumes that scattering is sufficiently weak that the wave inside the object can be approximated by the incident wave.

In simple terms, we approximate the effect of the material as a single scattering contribution.

### Approach B — Lippmann–Schwinger equation

This approach accounts for the interaction between the wave and the inhomogeneous material, including multiple scattering.

The comparison:

<div align="center">
<img src="docs/assets/tissue-born-vs-exact.png" width="95%" alt="Born approximation compared with the full Lippmann-Schwinger solution"/>
</div>

The Born approximation is useful, but its accuracy decreases when the scattering becomes stronger.

The full model captures interactions that the simpler approximation misses.

---

# 05. Now comes the difficult part: inverse imaging

So far, we have known the object and calculated what the sensors would observe.

But what if we reverse the situation?

Suppose we only have measurements collected around an unknown object.

Can we reconstruct its interior?

This is the **inverse problem**.

<div align="center">
<img src="docs/assets/reconstruction.png" width="95%" alt="Acoustic inverse reconstruction results"/>
</div>

Our reconstruction pipeline:

```text
       UNKNOWN OBJECT
              |
              v
       Send acoustic waves
              |
              v
       Measure scattered waves
              |
              v
          Add noise
              |
              v
       Apply reconstruction
              |
              v
       RECONSTRUCTED IMAGE
