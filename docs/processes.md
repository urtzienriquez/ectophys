# Processes, sources and decisions

The equations of each process, as printed in its source and as evaluated, are in the comments of
the code named in [code.md](code.md) (Source layout); the model description
(`paper/docs/model_description.pdf`) gives them in full. Where Tracy's paper is incomplete or
inconsistent, the model decides as follows.

## Decisions

- Eq. 19 prints the constant as 0.0214809; 214.809 is needed to reproduce Fig. 15 and
  the potentials quoted in the text.
- The core area A_c is not given; A_c = 3.1 W^(2/3) cm2 reproduces Table 3.
- The frog's specific heat is not given; the 3073 J/(kg K) of NicheMapR's ectotherm model is used.
  Fig. 8 implies about 2140 J/(kg K) (see the comparison).
- Soil uptake: Tracy's Table 6 and Fig. 18 predictions need a contact hemisphere of
  area 2 A_v (r0 = sqrt(A_v / pi)); Eq. 2 as printed gives half (option
  `uptake_radius = printed`).
- Soil capillary conductivity and diffusivity (Tracy used Gardner's curves of Fig. 1,
  not tabulated) come from Campbell's soil hydraulics (Campbell 1985), sandy loam by default.
- Below 0 C the skin evaporates at its actual temperature (over ice) by default, not at
  0 C (`skin_below_zero`).
- Radiation given per unit area (Tables 4, 5, 7) is applied to F A_s; Eq. 5 terms from
  diffuse sources are also multiplied by F so absorption and emission are consistent.
- Eq. 5 prints alpha sigma (A5 R_g + A6 R_s), but R_g and R_s are fluxes and Tracy's R_s
  (Brunt) already contains sigma T_a^4: no sigma is used. The ground reflects S cos z + s,
  not S + s, and the transmitted term a4 t A4 (S + s) is a factor 1 - c + c t of every
  solar term (cover fraction c, transmissivity t).
- "Other areas" prints the upper half of the body as (A_s + A_v)/0.5, which doubles it;
  (A_s + A_v)/2 is used, and (A_s + A_v)/2 - A_v for the lower half.
- Eq. 2 prints the equilibrium flux as the potential difference times the two
  resistances; Eq. I-13 divides by them, and is used. Eq. I-13 prints exp(s)^2 where Eq. 2
  prints exp(s^2); exp(s^2) is used.

Each of Tracy's equations is written in the code twice, as printed and as evaluated,
with the differences, where it is computed.

## References

- Abramowitz, M. and Stegun, I. A. (1964). Handbook of Mathematical Functions. National
  Bureau of Standards.
- Andrews, R. M. and Pough, F. H. (1985). Metabolism of squamate reptiles: allometric and
  ecological relationships. Physiological Zoology 58: 214-231.
- Bird, R. B., Stewart, W. E. and Lightfoot, E. N. (1960, 2002). Transport Phenomena. Wiley.
- Brent, R. P. (1973). Algorithms for Minimization without Derivatives. Prentice-Hall.
- Brunt, D. (1932). Notes on radiation in the atmosphere. Quarterly Journal of the Royal
  Meteorological Society 58: 389-420.
- Campbell, G. S. (1985). Soil Physics with BASIC. Elsevier; Campbell, G. S. and Norman,
  J. M. (1998). An Introduction to Environmental Biophysics. Springer.
- Chato, J. C. (1966). A survey of thermal conductivity and diffusivity data on biological
  materials. ASME paper 66-WA/HT-37.
- Churchill, S. W. (1983). Free convection around immersed bodies. In Heat Exchanger Design
  Handbook, Hemisphere.
- Dormand, J. R. and Prince, P. J. (1980). A family of embedded Runge-Kutta formulae.
  Journal of Computational and Applied Mathematics 6: 19-26; Hairer, E., Norsett, S. P.
  and Wanner, G. (1993). Solving Ordinary Differential Equations I. Springer.
- Golub, G. H. and Van Loan, C. F. (2013). Matrix Computations. 4th edition. Johns
  Hopkins University Press.
- Hairer, E. and Wanner, G. (1996). Solving Ordinary Differential Equations II: Stiff and
  Differential-Algebraic Problems. 2nd edition. Springer.
- Kooijman, S. A. L. M. (2010). Dynamic Energy Budget Theory for Metabolic Organisation.
  3rd edition. Cambridge University Press.
- Kearney, M. R. and Porter, W. P. (2017). NicheMapR - an R package for biophysical
  modelling: the microclimate model. Ecography 40: 664-674.
- Kearney, M. R. and Porter, W. P. (2020). NicheMapR - an R package for biophysical
  modelling: the ectotherm and Dynamic Energy Budget models. Ecography 43: 85-96.
- Kreith, F. (1965). Principles of Heat Transfer. International Textbook Co.
- Marques, G. M., Augustine, S., Lika, K., Pecquerie, L., Domingos, T. and Kooijman,
  S. A. L. M. (2018). The AmP project: comparing species on the basis of dynamic energy
  budget parameters. PLoS Computational Biology 14: e1006100.
- McAdams, W. H. (1954). Heat Transmission. McGraw-Hill.
- Pecquerie, L., Petitgas, P. and Kooijman, S. A. L. M. (2009). Modeling fish growth and
  reproduction in the context of the Dynamic Energy Budget theory to predict environmental
  impact on anchovy spawning duration. Journal of Sea Research 62: 93-105.
- Petzold, L. (1983). Automatic selection of methods for solving stiff and nonstiff
  systems of ordinary differential equations. SIAM Journal on Scientific and Statistical
  Computing 4: 136-148.
- Porter, W. P., Mitchell, J. W., Beckman, W. A. and DeWitt, C. B. (1973). Behavioral
  implications of mechanistic ecology. Oecologia 13: 1-54.
- Porter, W. P. and Tracy, C. R. (1984). Biophysical analyses of energetics, time-space
  utilization, and distributional limits. In Lizard Ecology, Harvard University Press.
- Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P. (1992). Numerical
  Recipes in C. 2nd edition. Cambridge University Press.
- Sharpe, P. J. H. and DeMichele, D. W. (1977). Reaction kinetics of poikilotherm
  development. Journal of Theoretical Biology 64: 649-670.
- Sousa, T., Domingos, T. and Kooijman, S. A. L. M. (2008). From empirical patterns to
  theory: a formal metabolic theory of life. Philosophical Transactions of the Royal
  Society B 363: 2453-2464.
- Tracy, C. R. (1976). A model of the dynamic exchanges of water and energy between a
  terrestrial amphibian and its environment. Ecological Monographs 46: 293-326.
- Tracy, C. R., Welch, W. R., Pinshow, B., Kearney, M. R. and Porter, W. P. (2016).
  Properties of air: a manual for use in biophysical ecology. 5th edition.
- Whitaker, S. (1972). Forced convection heat transfer correlations for flow in pipes,
  past flat plates, single cylinders, single spheres, and for flow in packed beds and tube
  bundles. AIChE Journal 18: 361-371.
