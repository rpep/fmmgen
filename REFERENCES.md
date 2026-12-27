# References

What each part of fmmgen is based on. The implementations are its own.

## Fast multipole and tree methods

- Barnes, J., & Hut, P. (1986). A hierarchical O(N log N) force-calculation algorithm. *Nature*, 324, 446-449. https://doi.org/10.1038/324446a0
- Greengard, L., & Rokhlin, V. (1987). A fast algorithm for particle simulations. *Journal of Computational Physics*, 73(2), 325-348. https://doi.org/10.1016/0021-9991(87)90140-9
- Carrier, J., Greengard, L., & Rokhlin, V. (1988). A fast adaptive multipole algorithm for particle simulations. *SIAM Journal on Scientific and Statistical Computing*, 9(4), 669-686. https://doi.org/10.1137/0909044 - the four lists of an adaptive tree.
- Beatson, R., & Greengard, L. (1997). A short course on fast multipole methods. In *Wavelets, Multilevel Methods and Elliptic PDEs*, Oxford University Press, ISBN 0 19 850190 0.
- Dehnen, W. (2002). A hierarchical O(N) force calculation algorithm. *Journal of Computational Physics*, 179(1), 27-42. https://doi.org/10.1006/jcph.2002.7026 - the traversal of pairs of cells.

## Cartesian expansions

- Visscher, P. B., & Apalkov, D. M. (2010). Simple recursive implementation of fast multipole method. *Journal of Magnetism and Magnetic Materials*, 322(2), 275-281. https://doi.org/10.1016/j.jmmm.2009.09.033
- Coles, J. P., & Masella, M. (2015). The fast multipole method and point dipole moment polarizable force fields. *The Journal of Chemical Physics*, 142(2), 024109. https://doi.org/10.1063/1.4904922

Trace-free expansions, `compress=True`:

- Coles, J. P., & Bieri, F. (2020). An optimizing symbolic algebra approach for generating fast multipole method operators. *Computer Physics Communications*, 251, 107081. https://doi.org/10.1016/j.cpc.2019.107081
- Fernando, I., Lin, C., & Klöckner, A. (2023). Automatic synthesis of low-complexity translation operators for the fast multipole method. https://arxiv.org/abs/2305.17867
- Applequist, J. (1989). Traceless cartesian tensor forms for spherical harmonic functions: new theorems and applications to electrostatics of dielectric media. *Journal of Physics A*, 22(20), 4303-4330. https://doi.org/10.1088/0305-4470/22/20/011
- Hinsen, K., & Felderhof, B. U. (1992). Reduced description of electric multipole potential in Cartesian coordinates. *Journal of Mathematical Physics*, 33(11), 3731-3735. https://doi.org/10.1063/1.529869
- Dehnen, W. (2014). A fast multipole method for stellar dynamics. *Computational Astrophysics and Cosmology*, 1, 1. https://doi.org/10.1186/s40668-014-0001-7
- NIST Digital Library of Mathematical Functions, chapter 10, Bessel functions. https://dlmf.nist.gov/10 - K0 and K1, for `yukawa_2d`.

## Spherical harmonics: `backend="spherical"`

- Cheng, H., Greengard, L., & Rokhlin, V. (1999). A fast adaptive multipole algorithm in three dimensions. *Journal of Computational Physics*, 155(2), 468-498. https://doi.org/10.1006/jcph.1999.6355 - M2L by rotation.
- White, C. A., & Head-Gordon, M. (1996). Rotating around the quartic angular momentum barrier in fast multipole method calculations. *The Journal of Chemical Physics*, 105(12), 5061-5067. https://doi.org/10.1063/1.472369 - the same.
- Ivanic, J., & Ruedenberg, K. (1996). Rotation matrices for real spherical harmonics. Direct determination by recursion. *The Journal of Physical Chemistry*, 100(15), 6342-6347. https://doi.org/10.1021/jp953350u, with the corrections of 1998, https://doi.org/10.1021/jp9833350

## Kernel-independent FMM (KIFMM): `backend="kernel-independent"`

- Ying, L., Biros, G., & Zorin, D. (2004). A kernel-independent adaptive fast multipole algorithm in two and three dimensions. *Journal of Computational Physics*, 196(2), 591-626. https://doi.org/10.1016/j.jcp.2003.11.021 - the method.
- Wang, T., Yokota, R., & Barba, L. A. (2021). ExaFMM: a high-performance fast multipole method library with C++ and Python interfaces. *Journal of Open Source Software*, 6(61), 3145. https://doi.org/10.21105/joss.03145 - [exafmm-t](https://github.com/exafmm/exafmm-t) was the inspiration for this backend.

## Interpolation, or black-box FMM: `backend="interpolation"`

- Fong, W., & Darve, E. (2009). The black-box fast multipole method. *Journal of Computational Physics*, 228(23), 8712-8725. https://doi.org/10.1016/j.jcp.2009.08.031 - the method.
- Blanchard, P., Coulaud, O., & Darve, E. (2015). Fast hierarchical algorithms for generating Gaussian random fields. Inria research report. https://inria.hal.science/hal-01228519 - evenly spaced points, which make M2L a convolution.

## Software

- [Eigen](https://eigen.tuxfamily.org) computes the singular value decompositions of the kernel-independent backend.
- [SymPy](https://www.sympy.org) derives and simplifies the operators.
