# Bands of polaritonic and metallic photonic crystals

Compute bands of 2D crystals whose rods have a frequency-dependent permittivity (polar crystals or metals).

![Output of the example](example.png)

## Background

Near a lattice vibration or below the plasma frequency the permittivity depends strongly on frequency, so the usual eigenvalue problem is no longer linear. Adding the material polarisation as extra unknowns makes it linear again and gives all bands at once.

## Requirements

- Tested with MATLAB R2024b (24.2) on Windows 11. No toolbox is needed.
- Everything else is in this repository.

## How to run

1. Download this repository and open it as the current folder in MATLAB.
2. Type:

```matlab
test_tool      % checks the installation, prints PASS
run_example    % runs the example and draws the figure
```

Choose the `polar` or `drude` model and its frequencies in units of 2*pi*c/a. The example shows both.

## Files

| File | Content |
|---|---|
| `bands_dispersive.m` | 2D photonic crystal of polaritonic or metallic (Drude) rods. |
| `example.png` | figure made by the example |
| `run_example.m` | example |
| `test_tool.m` | automatic checks |

## Functions: inputs and outputs

```text
[w,kx,ticks] = bands_dispersive(p)
  BANDS_DISPERSIVE  2D photonic crystal of polaritonic or metallic (Drude) rods.
     E parallel to the rods. The frequency-dependent permittivity turns the
     plane-wave problem into a polynomial eigenvalue problem in w^2:
       'polar': eps = einf*(wL^2-w^2)/(wT^2-w^2)     'drude': eps = 1 - wp^2/w^2
     p.lattice 'square'|'hex', p.r radius/a (Inf fills all space), p.eps_bg
     p.model, p.einf, p.wT, p.wL  or  p.wp   (all frequencies in units 2*pi*c/a)
     p.N plane waves -N..N (5), p.nk points per edge (8), p.k optional k list (2*pi/a)
     w  all eigenfrequencies, ascending, one column per k. In the polar model many
        nearly flat phonon-like branches pile up just below and at wT.
```

## Checks

Exact phonon-polariton and plasma branches in the uniform limit; static limit; every mode solves the static problem at its own permittivity.

## Limits

Field parallel to the rods, no damping. The dense set of flat bands near the transverse frequency is physical and converges slowly.

## Origin

- Author: G. Alagappan
- Original codes: 2011-12-13 and 2012-02-14
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2011-12-13 and 2012-02-14; rewritten or packaged in December 2026.

## Please cite

If you use this code in your work, please cite:

- G. Alagappan and A. Deinaga, "Optical Modes of Dispersive Periodic Nanostructure", Progress in Electromagnetics Research B 52, 1 (2013). https://doi.org/10.2528/PIERB13040903

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
