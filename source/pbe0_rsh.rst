Selectable range-separated PBE0 parameters
==========================================

Select the adopted RSH mode with ``xc='pbe0'`` and ``pbe0_rsh_file`` in a
new GS and its RT. Leaving the filename empty retains ordinary PBE0.
Ordinary HSE06 remains available through ``xc='hse06'`` and
``hse_omega=0.11d0``, without an RSH file. Alpha and mu are fixed across GS/RT;
a rigid gap shift used to compare spectra is postprocessing only.

The source distribution retains all 23 rows of Skone, Govoni and Galli,
Phys. Rev. B 93, 235106 (2016), Table I, in
``samples/rsh_parameters/skone2016/parameters.csv``. Its adjacent catalogue
provides 68 explicit available-column selection files. For example::

   &functional
    xc='pbe0'
    pbe0_rsh_file='/path/to/skone2016/Si-erfc-fit.rsh'
   /

Use this same record in RT. The native reader pins the versioned literature
table: editing the CSV alone does not change runtime parameters. The chosen
column is explicit (``ws``, ``tf``, ``erfc-fit`` or ``tf-fit``); missing fitted
entries are errors, never an automatic substitution. The short-range fraction
is 0.25, long-range fraction is 1/epsilon_infinity, and mu is in inverse bohr.
Material names refer to the source calculation, not arbitrary phases or liquid
water. Catalogue inclusion does not enable unsupported spin/magnetic RT or
bypass finite-cell kernel positivity checks for alpha greater than 0.25.

The completed Si comparison inputs are in
``samples/pbe0_rsh_si/literature_k4``: Nr=12 cubed, Nk=4 cubed, each 8 MPI,
coordinate-orbit symmetry and learned ACE teacher interval 16. This validates
execution, not sampling convergence or a generally sufficient teacher interval.
For an unlisted material, use the separate LDA/LSDA-reference W workflow below.

This experimental CPU mode uses a separate insulating LDA screening calculation
to parameterize fixed-ion, unpolarized, native k-point PBE0 GS and real-space RT.
The standard screening reference is LDA/LSDA; this first export implementation
supports unpolarized PZ LDA. It does not silently replace LDA screening with
TB-mBJ, KLI-SIC or hybrid screening.

Input variables
---------------

All three variables belong to ``&functional``:

* ``hsex_rsh_file``: character path, default empty (disabled). With ``xc='pz'``,
  ``yn_hsex_prepare_w='y'`` and ``hsex_w_solver='sternheimer'``, export fitted
  parameters after successful GS and full W construction. An existing record
  is preserved and causes rejection. Diagnostic-only, metallic, spinor and
  fractional-occupation screening modes cannot export this initial model.
* ``hsex_rsh_scalarization``: character, default ``'isotropic'``. This rejects
  optical tensors differing from their scalar trace average by more than 0.1%
  in any component. Explicit ``'trace'`` permits scalarization of an anisotropic
  sampled tensor. The original tensor and the selection are saved.
* ``pbe0_rsh_file``: character path, default empty (ordinary PBE0). Read a complete
  exported record with ``xc='pbe0'`` in a new GS calculation and in its RT.
  Records always use atomic units, irrespective of the input unit system;
  mu is in inverse bohr. They contain the fit, optical tensor, cell, k/q meshes
  and W cutoff. Keep the source revision and executable SHA256 with them.

The long-range exchange fraction is

.. math::

   \alpha = [\mathrm{Tr}(\epsilon_M)/3]^{-1}.

The optical tensor includes local fields. Finite-q inverse dielectric heads
including local fields are fitted to

.. math::

   \epsilon^{-1}_{\mathrm{head}}(Q)
   = 1-(1-\alpha)\exp[-Q^2/(4\mu^2)].

The fit uses equal point weights and ``0 < Q^2 <= 3 Q_min^2``, requires at least
two distinct radii, and prints the absolute RMS residual. It is a scalar
effective model, not a reconstruction of the full W matrix. Neither alpha nor
mu is inferred from the nearest finite-q head alone. Coarse shifted k meshes
can give anisotropic tensors even in cubic crystals. Choosing ``'trace'`` does
not establish sampling convergence or the validity of an isotropic model.

Corrected GS and RT
-------------------

The short-range fraction remains beta=0.25. The continuum Fock kernel is

.. math::

   [\beta\,\mathrm{erfc}(\mu r)+\alpha\,\mathrm{erf}(\mu r)]/r.

Both the nonlocal exchange and its semilocal PBE complement are changed.
The functional is the combination
``(alpha/beta)*PBE0 + (1-alpha/beta)*HSE(mu)``. The existing full-range spherical
Coulomb cutoff and short-range reciprocal-space prescription are retained;
finite-cell/k-mesh convergence must therefore be checked. A negative sampled
combined kernel is rejected before ACE construction, which can restrict
alpha>beta at finite cutoff. Alpha=beta recovers ordinary PBE0 exactly.

Use native CPU k-only MPI exchange, ``yn_hse_wannier='n'``,
``exx_ace_support='occupied'``, ``exx_mlwf_radius=0`` and
``exx_mlwf_norm_fraction=0``. GS may contain empty states for diagonalization.
RT can read only the occupied prefix after all omitted occupations are checked
to be zero in the GS certificate and occupation file. Parameter mismatch
between GS and RT is rejected. Alpha and mu remain fixed during RT; W is not
recomputed from the corrected-PBE0 Hamiltonian.

Optional RT acceleration uses ``exx_k_algorithm='pair'`` and
``exx_factor_mode='learned'`` with ``propagator='hse_taylor4'`` and
``yn_predictor_corrector='y'``. The pair algorithm uses Hermitian exchange-pair
symmetry, not crystal irreducible-k reduction. For an initial test use
``exx_factor_n_teach=3`` and ``exx_factor_exact_interval=4``; compare against
ordinary ACE for the application. Exact teacher/correction steps remain.
Learning is an RT acceleration, not a fit of alpha or mu.

With a valid retained crystal group, ``exx_k_algorithm='orbits'`` reduces one
real-space coordinate to symmetry representatives before the k FFTs. It also
uses representative k points. This is distinct from Hermitian upper-pair
reuse. ``auto`` gives crystal FFT reuse precedence when this symmetry route is
available. Use the same ``sym.dat`` in GS and RT; all retained operations must
preserve the field direction, cell, atomic species and discrete grid. The
current mapping supports exact fractional signed permutations, including the
validated nonorthogonal-cell phases and Cartesian rotations.

Spatial/Wannier exchange, accelerators, geometry optimization, MD, CN and RT
checkpoint restart remain unsupported for this initial RSH mode.

Explicit literature parameters
------------------------------

Alternatively, ``pbe0_rsh_file`` may name a file containing::

   SALMON_RSH_LITERATURE_V1
   Skone-Govoni-Galli-PRB93-235106-2016-TableI
   Si
   erfc-fit
   END_RSH_PARAMETERS

This selects epsilon_infinity=11.76, alpha=1/11.76, and mu=0.64 inverse bohr
from Skone, Govoni and Galli, Physical Review B 93, 235106 (2016), Table I.
Column choices are ``ws``, ``tf``, ``erfc-fit`` and ``tf-fit``. An absent fitted
entry is rejected, without silently choosing another column. Material and
column names are case-insensitive; phase selection remains the user's explicit
choice. The RSH long-range fraction is nonzero, so these mu values must not be
interpreted as material-specific HSE omega values. The selected source and
parameters are logged separately from calculated W fit statistics.

For materials without a suitable table entry, use the LDA/LSDA-reference W
workflow rather than implicitly substituting parameters or a different GS
functional. A tabulated formula such as H2O is not a general parameterization
of liquid water or arbitrary amorphous configurations.
