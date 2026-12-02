.. _List of input keywords:

List of input keywords
======================


'[Trial]' : These options are not tested well

.. _&calculation:

&calculation
------------

.. _theory:

theory
^^^^^^


character, default=''

   | Choice of a theory to be used in the calculation.
   | Options:
   |   ``dft``  / ground state calculation based on DFT
   |   ``dft_md``  / ab initio MD simulations based on DFT (electronic ground state)
   |   ``tddft_response``  / linear response TDDFT calculation in real time
   |   ``tddft_pulse``  / simulations under pulsed electric field based on TDDFT
   |   ``single_scale_maxwell_tddft``  / single-scale simulation coupling Maxwell and TDDFT
   |   ``multi_scale_maxwell_tddft``  / multiscale simulation coupling Maxwell and TDDFT
   |   ``maxwell``  / electromagnetic analysis using finite difference time domain (FDTD) method
   |   ``dft_k_expand`` / convert checkpoint data of dft with k-points calculation to that of larger supercell system with gamma-point
   |   ``sbe`` / [Trial] simulations under pulsed electric field based in semiconductor Bloch equation 
   |   ``maxwell_sbe`` / [Trial] multiscale simulation coupling Maxwell and semiconductor Bloch equation

.. _yn_md:

yn_md
^^^^^

[Trial] character, default='n'

   | Available for ``theory='dft'`` (ground-state MD) and ``theory='tddft_pulse'`` (Ehrenfest MD).
   | Switch for molecular dynamics calculation.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_opt:

yn_opt
^^^^^^


[Trial] character, default='n'

   | Available for ``theory='dft'``.
   | Switch for geometry optimization.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable


.. _yn_dc:

yn_dc
^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch for the divide-and-conquer DFT (DC-DFT) ground-state calculation.
   | Options:
   | ``'y'`` / enable DC-DFT
   | ``'n'`` / disable DC-DFT
   | See also the ``&dc`` namelist for fragment decomposition, buffer size, and DC-LCFO settings.

.. _yn_conventional_from_dcdft:

yn_conventional_from_dcdft
^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for conventional DFT and TDDFT calculations after a DC-DFT/DC-LCFO calculation.
   | Switch to read Kohn-Sham orbitals reconstructed by the DC-LCFO method and use them as initial orbitals for a conventional calculation.
   | If ``yn_conventional_from_dcdft='y'`` is specified, SALMON reads DC-DFT/DC-LCFO data stored in the ``data_dcdft`` directory and starts a    conventional DFT or real-time TDDFT calculation from the reconstructed global Kohn-Sham orbitals.
   | Options:
   | ``'y'`` / read DC-DFT/DC-LCFO data and use the reconstructed orbitals
   | ``'n'`` / do not read DC-DFT/DC-LCFO data

.. _&control:

&control
--------

.. _sysname:

sysname
^^^^^^^

character, default='default'

   | Available for all options of ``theory``.
   | A prefix of output files.

.. _base_directory:

base_directory
^^^^^^^^^^^^^^

character, default='./'

   | Available for all options of ``theory``.
   | Name of a directory where major output files are stored.

.. _yn_restart:

yn_restart
^^^^^^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory`` and ``theory='maxwell'``.
   | Whether to continue previous calculation (restart) or start a new calculation.
   | Options:
   |   ``'y'`` / enable (restart)
   |   ``'n'`` / disable (new calculation)
   | When restarting an MD calculation (``theory='dft_md'`` or ``yn_md='y'``), atomic coordinates are read from the restart data. Do not specify ``file_atom_coor``, ``file_atom_red_coor``, ``&atomic_coor``, or ``&atomic_red_coor`` together with ``yn_restart='y'``; such input is rejected as an error.

.. _directory_read_data:

directory_read_data
^^^^^^^^^^^^^^^^^^^

character, default='restart/'

   | Available for ``yn_restart='y'``.
   | Directory name to read data that are required in the present calculation (restart) and were generated in previous calculations. For TDDFT based options, it specifies the name of the directory containing ground state results that were stored in 'data_for_restart'. When restarting from a checkpoint, it specifies the name of the directory that contains the checkpoint data.

.. _yn_self_checkpoinnt:

yn_self_checkpoint
^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory``.
   | With this option, each process writes/reads the restart (and checkpoint) data independently (self data format) so that the restart cost is reduced for large systems. Note that the number of processes and their assignments must be unchanged in restarting. The data is written out into 'checkpoint_gs_XXXXXX/' (DFT) or 'checkpoint_rt_XXXXXX/' (TDDFT).
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _checkpoint_interval:

checkpoint_interval
^^^^^^^^^^^^^^^^^^^

integer, default=-1

   | Available for the DFT/TDDFT based options of ``theory`` and ``theory='maxwell'``.
   | Interval of time steps (iteration steps) to write down the checkpoint data during the time-propagation (SCF iteration). Checkpoint data will not be written if a negative value is set.

.. _yn_reset_step_restart:

yn_reset_step_restart
^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``yn_restart='y'`` in the DFT/TDDFT based options of ``theory``.
   | With this option, the counter of the SCF iteration step (for DFT) or the counter of the time propagation step (for TDDFT) is reset to 0 at the restart. In the SCF iteration, the density data in the previous SCF iteration step are abondoned.

.. _read_gs_restart_data:

read_gs_restart_data
^^^^^^^^^^^^^^^^^^^^

character, default='all'

   | Available for ``yn_restart='y'`` with ``theory='dft'``.
   | Specify which data are read in the restart. Specified data that are generated in the previous calculation and are contained in the restart (or checkpoint) directory are used in restarting the SCF iteration of DFT. The default option ``'all'`` indicates the complete restart. In other options, a part of restart data are used (other data are prepared in the same way as in the initial SCF step).
   | Options:
   |   ``all``  / all of restart data are read
   |   ``all:single``  / same as ``all`` option but the data is read in the single file format even though the self data format is specified with ``yn_self_checkpoint='y'`` (i.e., the restart data is read in the single file format while written out in the self format)
   |   ``rho_inout``  / only electron densities including those of previous iteration steps are read (from rho_inout.bin file)
   |   ``rho_inout:single``  / same as ``rho_inout`` option but the data is read in the single file format even though the self data format is specified with ``yn_self_checkpoint='y'``
   |   ``rho``  / only the latest electron density is read (from user-made data)
   |   ``wfn``  / only orbital wavefunctions are read

.. _write_gs_restart_data:

write_gs_restart_data
^^^^^^^^^^^^^^^^^^^^^

character, default='all'

   | Available for ``theory='dft'``.
   | Options
   |   ``all``  / all of restart data are written out
   |   ``rho_inout``  / only electron densities including those of previous iteration steps are written out
   |   ``wfn``  / only orbital wavefunctions are written out
   |   ``checkpoint_only`` / the restart data are outputted only in the self data format (separated data for each process) at the last step into 'checkpoint_gs_XXXXXX/' directory (``yn_self_checkpoint='y'`` is required) without generating the restart data into 'data_for_restart/' directory in the single file format.
   | Output data files are written out in the restart (or checkpoint) directory.
   | The default option ``'all'`` gives the complete set of restart data.

.. _time_shutdown:

time_shutdown
^^^^^^^^^^^^^^

[Trial] real(8), default=-1d0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Timer for automatic shutdown. The unit is second.
   | If a negative time is set, the automatic shutdown will not be performed.

.. _method_wf_distributor:

method_wf_distributor
^^^^^^^^^^^^^^^^^^^^^

character, default='single'

   | Available for the DFT/TDDFT based options of ``theory``.
   | A method to save/load orbital wavefunctions.
   | Options
   |   ``single``: all orbital wavefunctions are saved(loaded) to(from) a single file.
   |   ``slice`` : each orbital wavefunction is saved(loaded) to(from) a file. This choice reduces the I/O costs, and increase the flexiblility in handling files for large systems.

.. _nblock_wf_distribute:

nblock_wf_distribute
^^^^^^^^^^^^^^^^^^^^

integer, default='16'

   | Available for ``method_wf_distributor='slice'``.
   | In the 'slice' mode, ``nblock_wf_distribute`` files are saved in one directory.

.. _&units:

&units
------

.. _unit_system:

unit_system
^^^^^^^^^^^

character, default='au'

   | Unit system to be used in input variables and some of output files.
   | If ``unit_system = 'A_eV_fs'`` is chosen, Angstrom for length, eV for energy, and fs for time are adopted.
   | For isolated systems specified by ``yn_periodic = 'n'`` in ``&system``, a unit of 1/eV is used for the output files of DOS and PDOS if ``unit_system = 'A_eV_fs'`` is specified, while atomic unit is used if not. For other output files, the Angstrom/eV/fs units are used irrespective of the input keyword. For periodic systems specified by ``yn_periodic = 'n'`` in ``&system``, the unit system specified by this input keyword is used for most output files. To confirm the unit, see the first few lines of output files.
   | Options:
   |   ``'au'`` or ``'a.u.'`` / atomic unit system
   |   ``'A_eV_fs'`` / Angstrom-eV-fs unit system

.. _&parallel:

&parallel
---------

.. _nproc_k:

nproc_k
^^^^^^^

.. _nproc_ob:

nproc_ob
^^^^^^^^

.. _nproc_rgrid(3):

nproc_rgrid(3)
^^^^^^^^^^^^^^

integer, default=0

   | Options:
   |   ``nproc_k``/ Number of MPI parallelization for k-points of electron orbitals.
   |   ``nproc_ob``/ Number of MPI parallelization for orbital index of electron orbitals.
   |   ``nproc_rgrid(3)'``/ Number of MPI parallelization for each direction of real-space grid that are used for electron orbitals and density.
   |
   | Defaults are ``0`` for ``nproc_k``/``nproc_ob`` and ``(0,0,0)`` for ``nproc_rgrid``. In the default choice, MPI assignment is achieved atomatically. Users can specify ``nproc_k``, ``nproc_ob``, and ``nproc_rgrid`` manually. In that case, there are several constraints that should be fulfilled:
   |   ``nproc_k`` must be set to ``1`` for ``&system/yn_periodic='n'``.
   |   ``nproc_k`` and ``nproc_ob`` must be set to ``1`` for ``theory='maxwell'``.
   |   ``nproc_k`` \* ``nproc_ob`` \* ``nproc_rgrid(1)`` \* ``nproc_rgrid(2)`` \* ``nproc_rgrid(3)`` \= total number of processes.

.. _yn_ffte:

yn_ffte
^^^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory`` with ``&system/yn_periodic='y'``
   | For periodic systems, SALMON uses Fourier transformation to solve a poisson equation.
   | This switch selects if FFTE library is used or not. If FFTE is not used, the Fourier transformation in a simple algorithm is carried out.
   | Options
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   |
   | To enable it, following relations must be satisfied.
   |   ``mod(num_rgrid(1), nproc_rgrid(2)) == 0``
   |   ``mod(num_rgrid(2), nproc_rgrid(2)) == 0``
   |   ``mod(num_rgrid(2), nproc_rgrid(3)) == 0``
   |   ``mod(num_rgrid(3), nproc_rgrid(3)) == 0``

.. _yn_fftw:

yn_fftw
^^^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory`` with both ``&system/yn_periodic='y'`` and ``&system/yn_periodic='n'``.
   | For isolated systems, this option is effective when ``&poisson/method_poisson='ft'``
   | This switch selects if FFTW library is used or not. If FFTW is not used, the discrete Fourier transformation in a simple algorithm is carried out.
   | Caution: This variable is effective only when ``--enable-fftw`` is specified at the configure.
   | Options
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_scalapack:

yn_scalapack
^^^^^^^^^^^^

character, default='n'

   | Available for ``&calculation/theory='dft' or 'dft_md'``
   | To calculate large systems, an eigenvalue problem in the subspace diagonalization becomes a bottle-neck in the ground state calculation. In SALMON, ScaLAPACK library can be used to solve the eigenvalue problem.
   | To enable it, it is necessary to link ScaLAPACK library when you build SALMON.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_gramschmidt_blas:

yn_gramschmidt_blas
^^^^^^^^^^^^^^^^^^^

character, default='y'

   | Available for ``&calculation/theory='dft' or 'dft_md'``
   | This switch selects if BLAS library is used or not in Gram Schmidt routines.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_eigenexa:

yn_eigenexa
^^^^^^^^^^^

character, default='n'

   | Available for ``&calculation/theory='dft' or 'dft_md'``
   | SALMON can use RIKEN R-CCS EigenExa library to solve eigenvalue problem in subspace diagonalization. It is more efficient than ScaLAPACK to diagonalize matrices of large dimension. To enable it, it is necessary to link both ScaLAPACK and EigenExa libraries when you build SALMON.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_diagonalization_red_mem:

yn_diagonalization_red_mem
^^^^^^^^^^^^^^^^^^^^^^^^^^

character, Default='n'

   | Available for ``&parallel/yn_scalapack='y'`` or ``&parallel/yn_eigenexa='y'``
   | This option reduces memory consumption in using ScaLAPACK/EigenExa libraries.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _process_allocation:

process_allocation
^^^^^^^^^^^^^^^^^^

character, default='grid_sequential'

   | This controlls the order of process allocation.
   | Options:
   |   ``'grid_sequential'``    / real-space grid major ordering.
   |   ``'orbital_sequential'`` / orbital-space major ordering.
   |
   | Suggestion:
   |   ``&calculation/theory='dft' or 'dft_md'``            / ``'orbital_sequential'``
   |   ``&calculation/theory='tddft*' or '*maxwell_tddft'`` / ``'grid_sequential'``

.. _&system:

&system
-------

.. _yn_periodic:

yn_periodic
^^^^^^^^^^^

character, default='n'

   | Available for all options of ``theory``.
   | Specify boundary condition for electron orbitals.
   | Options:
   |   ``'y'`` / periodic systems (crystalline solids)
   |   ``'n'`` / isolated systems (molecules and nano-particles)

.. _spin:

spin
^^^^

character, default='unpolarized'

   | Available for the DFT/TDDFT based options of ``theory``.
   | It specifies the spin state of the system, spin-unpolarized (closed shell) or spin-polarized (open shell).
   | Options
   |   ``'unpolarized'`` / spin-unpolarized systems (default)
   |   ``'polarized'`` / spin-polarized systems
   |   ``'noncollinear'`` / noncollinear spin systems (see ``yn_spinorbit``)

.. _al(3):

al(3)
^^^^^

real(8), default=0d0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Spatial box size or lattice constants for cuboid cell (x, y, z).
   | For nonorthogonal cell, see ``al_vec1(3)``, ``al_vec2(3)``, ``al_vec3(3)``.

.. _al_vec1(3):

al_vec1(3)
^^^^^^^^^^

.. _al_vec2(3):

al_vec2(3)
^^^^^^^^^^

.. _al_vec3(3):

al_vec3(3)
^^^^^^^^^^

real(8), default=0d0

   | Available for ``yn_periodic = 'y'`` in the DFT/TDDFT based options of ``theory``.
   | Primitive lattice vectors for nonorthogonal cell. For cuboid cell, see ``al(3)``.

.. _nstate:

nstate
^^^^^^

integer, default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   |  of orbitals/bands to be calculated. In the time evolution calculation of dielectrics, only occupied orbitals are evolved even when more ``nstate`` is specified.

.. _nelec:

nelec
^^^^^

integer, default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Number of valence electrons in the system.

.. _nelec_spin(2):

nelec_spin(2)
^^^^^^^^^^^^^

integer, Default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Number of up/down-spin electrons are specified by ``nelec_spin(1)/nelec_spin(2)``.
   | This option is incompatible with ``nelec``. (If ``nelec_spin`` is specified, ``nelec`` is ignored.)

.. _temperature:

temperature
^^^^^^^^^^^

real(8), default=-1d0

   | Available for DFT-based options of ``theory``.
   | It specifies the temperature for electrons. The value must be given using the unit of energy as specified in ``&units/unit_system``.
   | The kelvin unit can also be used by the keyword ``temperature_k`` instead of ``temperature`` (see next).
   | Occupation numbers are updated in every SCF step in the following way.
   |   ``temperature < 0`` / the occupation numbers are fixed by ``nelec`` (appropriate for systems with energy gap).
   |   ``temperature = 0`` / redistribution of the occupation numbers by the step function (metallic system at zero temperature).
   |   ``temperature > 0`` / redistribution of the occupation numbers by the Fermi-Dirac distribution function.

.. _temperature_k:

temperature_k
^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for DFT-based options of ``theory``.
   | The same as ``temperature`` but kelvin is used as the unit.

.. _nelem:

nelem
^^^^^

integer, default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Number of atomic elements in the system.

.. _natom:

natom
^^^^^

integer, default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Number of atoms in the system.

.. _file_atom_red_coor:

file_atom_red_coor
^^^^^^^^^^^^^^^^^^

character, default='none'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Name of the file that contains atomic positions given in reduced coordinates. This option is incompatible with ``&system/file_atom_coor``, ``&atomic_coor``, and ``&atomic_red_coor``.

.. _file_atom_coor:

file_atom_coor
^^^^^^^^^^^^^^

character, default='none'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Name of the file that contains atomic Cartesian coordinates (The unit is specified by ``&units/unit_system``). This option is incompatible with ``&system/file_atom_coor``, ``&atomic_coor``, and ``&atomic_red_coor``.

.. _yn_spinorbit:

yn_spinorbit
^^^^^^^^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Option for the spin-orbit coupling using the j-dependent pseudopotential formalism [Theurich & Hill, PRB 64, 073106 (2001)]. For pseudopotential(s), the UPF or VPS file format is required.

   | Options
   |   ``'y'`` / enable (``spin='noncollinear'`` is required. For ``theory='dft’`` mode, ``method_mixing='simple’`` or ``method_mixing='simple_dm’`` is recommended.)
   |   ``'n'`` / disable (default)

.. _yn_symmetry:

yn_symmetry
^^^^^^^^^^^

[Trial] character, default='n'

   | Available for orthogonal cell system with the DFT/TDDFT based options of ``theory``.
   | Symmetry option. Pre-generated input file, "sym.dat", is necessary. (details are not explained in the current manual)

   | Options
   |   (e.g.) ``'yyn'`` / symmetry option is applied for the x and y direction (under applied electric field in the z-direction)
   |   ``'n'`` / disable

.. _absorbing_boundary:

absorbing_boundary
^^^^^^^^^^^^^^^^^^

[Trial] character, default='none'

   | Available for the TDDFT based option of ``theory`` with orthogonal unit cell.
   | Absorbing boundary condition for electrons. (T. Nakatsukasa et al., J. Chem. Phys., 114, 2550 (2001))
   | Options:
   |   ``'none'`` / disable (default)
   |   ``'z'`` / absorbing boundary region is set in z direction for ``'yn_periodic = 'y'``

.. _imagonary_potential_w0:

imaginary_potential_w0
^^^^^^^^^^^^^^^^^^^^^^

real(8), default='0d0'

   | Available when ``absorbing_boundary`` options is not ``'none'``.
   | Strength of the absorbing (imaginary) potential.

.. _imaginary_potential_dr:

imaginary_potential_dr
^^^^^^^^^^^^^^^^^^^^^^

real(8), default='0d0'

   | Available when ``absorbing_boundary`` options is not ``'none'``.
   | Thickness of the absorbing (imaginary) potential. For ``absorbing_boundary='z'``, the absorbing region is 0 < z < ``imagnary_potential_dr`` and ``al(3)``-``imagnary_potential_dr`` < z < ``al(3)``

.. _&atomic_red_coor:

&atomic_red_coor
----------------

   | Atomic coordinates in periodic systems (``'yn_periodoc = 'y'``) are specified in reduced coordinates using the following format:
   |
   |    'Si'	 0.00  0.00  0.00  1
   |    'Si'	 0.25  0.25  0.25  1
   |    ...
   |
   | Here, the information of atoms is ordered in row, the first row for the first atom, etc. The number of rows must be equal to ``&system/natom``. Atomic spicies are written in the first column although they are not used in the calculation. The second, third and fourth columns are reduced coordinates for the first, second and third directions, respectively. The fifth column is a serial number of the atom spieces, which is defined in ``&pseudo``.
   | This option is incompatible with ``&system/file_atom_red_coor``, ``&system/file_atom_coor``, and ``&atomic_coor``.

.. _&atomic_coor:

&atomic_coor
------------

   | Atomic coordinates are specified in the same way as ``atomic_red_coor`` but with length dimension. The unit chosen by ``&units/unit_length`` is applied.
   | This option is incompatible with ``&system/file_atom_red_coor``, ``&system/file_atom_coor``, and ``&atomic_red_coor``.

.. _&pseudo:

&pseudo
-------

.. _izatom(:):

izatom(:)
^^^^^^^^^

integer, default=-1

   | Available for the DFT/TDDFT based options of ``theory``.
   | Atomic number of the element. The size of array is equal to ``&system/nelem``.

.. _file_pseudo(:):

file_pseudo(:)
^^^^^^^^^^^^^^

character, default='none'

   | Available for the DFT/TDDFT based options of ``theory``.
   | File name of the pseudopotential file. The size of array is equal to ``&system/nelem``.

.. _lmax_ps(:):

lmax_ps(:)
^^^^^^^^^^

integer, default=-1

   | Available for the DFT/TDDFT based options of ``theory``.
   | Maximum angular momentum of pseudopotential projectors.
   | If not given, values specified in the pseudopotential file will be used. The size of array is equal to ``&system/nelem``.

.. _lloc_ps(:):

lloc_ps(:)
^^^^^^^^^^

integer, default=-1

   | Available for the DFT/TDDFT based options of ``theory``.
   | Angular momentum of the pseudopotential that will be treated as local. The size of array is equal to ``&system/nelem``.

.. _yn_psmask(:):

yn_psmask(:)
^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Fourier filtering for pseudopotentials. The size of array is equal to ``&system/nelem``.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _alpha_mask(:):

alpha_mask(:)
^^^^^^^^^^^^^

[Trial] real(8), default=0.8d0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Parameter for the Fourier filtering of the pseudopotential. The size of array is equal to ``&system/nelem``.

.. _gamma_mask(:):

gamma_mask(:)
^^^^^^^^^^^^^

[Trial] real(8), default=1.8d0)

   | Available for the DFT/TDDFT based options of ``theory``.
   | Parameter for the Fourier filtering of the pseudopotential. The size of array is equal to ``&system/nelem``.

.. _eta_mask(:):

eta_mask(:)
^^^^^^^^^^^

[Trial] real(8), default=15.0d0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Parameter for the Fourier filtering of the pseudopotential. The size of array is equal to ``&system/nelem``.

.. _&functional:

&functional
-----------

.. _xc:

xc
^^

character, default='none'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Exchange-correlation functional to be used.
   | In the present version, functionals 'PZ', 'PZM' and 'TBmBJ' are available for both ``yn_periodic = 'y' and 'n'`` calculations in the adiabatic approximation.
   | Options:
   |   ``'PZ'``: Perdew-Zunger LDA :Phys. Rev. B 23, 5048 (1981).
   |   ``'PZM'``: Perdew-Zunger LDA with modification to improve sooth connection between high density form and low density one. :J. P. Perdew and Alex Zunger, Phys. Rev. B 23, 5048 (1981).
   |   ``'TBmBJ'``: Tran-Blaha meta-GGA exchange with Perdew-Wang correlation. :Fabien Tran and Peter Blaha, Phys. Rev. Lett. 102, 226401 (2008). John P. Perdew and Yue Wang, Phys. Rev. B 45, 13244 (1992). This potential is known to provide a reasonable description for the bandgap of various insulators. For this choice, the additional mixing parameter 'cval' may be specified. See below.
   |   ``'r2scan'``:  r2SCAN meta-GGA functional [J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)].

Periodic KLI-SIC (development branch)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With built-in PZ LSDA and native Wannier/FFTW support, set
``kli_mode`` in ``&functional`` to ``static`` for a periodic, collinear,
fixed-ion ground state starting from converged LSDA orbitals. The default
is ``off``. For real-time propagation from the static KLI checkpoint, select
``frozen`` to keep the SIC potential fixed or ``instantaneous`` to update it
with the occupied orbitals at each predictor and corrector.

``kli_local_tol`` sets the localization threshold (default equivalent to
1e-5 Ha); ``kli_hartree_tol`` bounds the auxiliary-box action difference
(default equivalent to 1e-3 Ha). Both use the energy unit of ``unit_system``.
``kli_solve_tol`` is the numerical acceptance threshold for the KLI solver
(default 1e-8 in its atomic-unit formulation). All tolerances must be finite
and positive. ``kli_maxiter`` limits localization iterations (default 128).
Static calculations check the auxiliary box; for instantaneous propagation
enable the same diagnostic with ``yn_kli_rt_box_check='y'`` (default: ``'n'``).

For a static KLI reference with induced Hartree only, use
``kli_mode='hsex_hartree'``. To add induced screened exchange, use
``kli_mode='hsex'`` and place the microscopic static RPA screening file
``hsex-w.bin`` in the RT working directory. Both modes freeze the initial
LSDA and SIC XC potentials and propagate occupied grid orbitals. They support
closed-shell cubic insulators, a transverse impulse, the full uniform k mesh,
k-only MPI decomposition, and midpoint predictor/corrector propagation.
Generate W from the matching KLI ground state using the internal preparation
described below. For external reference calculations, set
``yn_out_kli_hamiltonian='y'`` (default ``'n'``) in
``&functional`` for a static KLI GS or a frozen run started from it. In a
fresh directory this writes the field-free grid Hamiltonians for use with
the preparation tool's ``--hamiltonians`` Sternheimer backend. This direct
solver uses only occupied orbitals and supports closed-shell full-mesh
k-only decomposition; its grid-matrix storage scales quadratically with
the number of real-space points.

For a time-dependent TB-mBJ comparison, use ``xc='tbmbj'`` in the GS and RT.
In GS set ``kli_mode='off'``, save the restart, and compute W from that
TB-mBJ reference. In RT, select
``kli_mode='hsex_hartree'`` (TB-mBJ and induced Hartree) or ``'hsex'`` (also
induced screened exchange). Both require midpoint predictor/corrector and
re-evaluate TB-mBJ on the predicted and corrected occupied orbitals.
Use the same ``cval`` setting for GS and RT.

With ``USE_HSE=ON``, SALMON can generate ``hsex-w.bin`` directly after GS
convergence. Set ``yn_hsex_prepare_w='y'`` (default ``'n'``) in ``&functional``.
This supports periodic static KLI, TB-mBJ, unpolarized PZ LDA, and finite-temperature PZ with SOC
on a full uniform k mesh with k-only MPI decomposition. For PZ with SOC,
``yn_hsex_head_only='y'`` (default ``'n'``) limits the calculation to
the small-q extrapolation diagnostic and writes ``hsex-spinor-head-samples.bin``.

For a filled, gapped manifold, internal screening computes the optical head
and wings with occupied-state Sternheimer solves using the analytic
``dH/dk`` action. The local-field dielectric tensor controls the Gamma-cell
integral and the interpolation tail. The output reports this tensor with
``HSEX_W_EPS_LONGWAVE`` and the shortest finite-q estimate with
``HSEX_W_EPS_FINITE_Q``. The Gamma cell uses an equal-volume sphere with
converged angular and radial quadratures. Metallic and partially occupied
manifolds require the finite-q metallic extrapolation checks.

For a TB-mBJ HSEX pump-probe calculation, set ``yn_hsex_update_w='y'``
(default ``'n'``), ``projection_option='td'``, and ``hsex_screen_step`` to
the RT step at which to project the propagated states and recompute W.
``hsex_screen_step`` defaults to 0. Provide enough projection bands to
capture the excited population. ``hsex_probe_w`` defaults to ``'none'``.
Leave it at that value for an internal update, or specify a path to an
external pump screening file for replacement at the selected step.

At the selected screening step, the TD projection uses the endpoint vector
potential and the frozen local TB-mBJ potential together with the same HSEX
operator as propagation. Projected nonthermal occupations are used directly;
there is no Fermi-Dirac refill or occupation rescaling. This diagonal-occupation
approximation discards coherences between projection eigenstates.

* ``hsex_projection_capture_tol`` is the maximum unrepresented norm of any
  occupied propagated orbital, default ``1e-8`` (strictly between 0 and 1).
  ``HSEX_PROJECTION_CAPTURE`` and ``HSEX_PROJECTION_POP`` report capture,
  electron loss, and electron/hole populations before W is generated.
* ``hsex_projection_max_states`` bounds the projection-only auxiliary states.
  Default 0 permits growth up to ``min(2*nstate, number of real-space points)``.
  An explicit positive limit must be at least ``nstate`` and cannot exceed
  the real-space dimension. ``nstate`` remains the initial GS projection size
  and must be available in the GS restart. If capture fails, only auxiliary
  states are enlarged and the same endpoint Hamiltonian is diagonalized again.
  Propagated RT orbitals and their occupations remain unchanged. Reaching the
  cap stops before replacing W. Automatic growth currently supports scalar CPU
  calculations with k-only MPI and LAPACK; GPU, ScaLAPACK and EigenExa runs
  must provide enough initial GS projection states to avoid growth. Restart
  reloads the GS projection states and can regrow on a subsequent update;
  active-W checkpoint formats are unchanged.

An opt-in finite-q equilibrium PDEP diagnostic is available through
``hsex_pdep_rank`` (default 0: disabled, -1: full-G Sternheimer reference,
positive: retained PDEP rank), ``hsex_pdep_qpoint`` (default ``1,0,0``, integer
q-mesh coordinates), and ``hsex_pdep_reference`` (default
``pdep-reference.bin``). It requires CPU scalar insulating GS preparation,
``hsex_w_solver='sternheimer'``, uniform full k weights and k-only MPI.
Reference and rank variants must run in separate new directories/processes.
The reference writes a new probe-response file; rank variants validate and read
it. Production W is not published or replaced in this diagnostic. Gamma is
rejected and production head/wings are unchanged. One empty GS state is needed
only for BSE-direct observable probes; screening itself uses occupied states.
Reported time includes basis construction. The Krylov subspace has dimension
``min(NG,2*rank+8)``; inspect Ritz residuals as well as observable errors.

For equilibrium amorphous or liquid supercells at Gamma, an opt-in production
PDEP mode is selected by ``hsex_w_solver='pdep'`` together with
``yn_hsex_prepare_w='y'`` and ``num_kgrid=1,1,1``. This mode writes the normal
screening W file. It supports scalar, closed-shell insulating PZ LDA or TB-mBJ
GS on CPU with ``nproc_k=1`` and ``nproc_rgrid=1,1,1``; occupied source bands
can be distributed using ``nproc_ob``. Occupied projectors and the complete
real-space grid are currently replicated on each rank. SOC, metals, finite
temperature, GPU and nonthermal RT W updates are outside this Gamma mode.
Existing HSEX RT parallelization restrictions remain unchanged.

* ``hsex_pdep_rank=0`` selects an initial rank of
  ``min(2*Noccupied, NG_body+3)`` in this Gamma production mode. A positive
  value selects an explicit retained rank. This differs from the finite-q
  diagnostic above, where 0 disables PDEP.
* ``hsex_pdep_tol`` (default ``1e-6``) and ``hsex_pdep_maxiter`` (default 40)
  control the iterative eigenpotential residual and maximum iterations.
  Residual convergence does not establish physical rank convergence: compare
  W or observables while increasing rank. No fixed 1-percent accuracy is imposed.
* ``hsex_pdep_basis_read`` and ``hsex_pdep_basis_write`` default to ``'none'``.
  A saved basis supplies only an initial subspace; the current Hamiltonian
  response is always recalculated. Cell, grid, G ordering, cutoff, occupied
  count and rank must match. Atomic positions may change. Output files must
  be new, and read/write paths must differ; an existing cache is not overwritten.

Gamma uses analytic optical head and wings, including local fields and the
same Gamma-cell quadrature as the full-G reference. For that reference use
``hsex_w_solver='sternheimer'`` and ``hsex_pdep_rank=0`` at Gamma.
Screening uses occupied states without an empty-band sum; GS must also provide
an empty eigenstate to check that the occupied manifold is gapped.
See ``samples/hsex_gamma_pdep/water_gs.inp`` for a small functional test.
Its cutoff, cell and retained rank are not converged liquid-water settings.

A fixed-target-k compression diagnostic is enabled by
``hsex_reduced_target`` (default 0: disabled, positive: one-based index in the
full electronic k mesh). It compares independent occupied-state Sternheimer
CG solutions against a common projected response space, with exact source
energy shifts. It requires equilibrium scalar, closed-shell insulating CPU GS,
``yn_hsex_prepare_w='y'``, ``hsex_w_solver='sternheimer'``, ``hsex_pdep_rank=0``,
full uniform k weights, no symmetry, and k-only MPI. This diagnostic returns
without publishing or replacing a W file.

* ``hsex_reduced_qcount`` (default 4) selects that many shortest nonzero q
  points on ``hsex_w_qgrid``; tied radii follow mesh enumeration order. The
  count must be smaller than the number of q points. Gamma head/wings are
  outside this test. Every selected q must contain at least one cutoff G.
* ``hsex_reduced_maxrank`` (default 384) caps the shared response-space size.
* ``hsex_reduced_tol`` (default ``1e-6``, between 0 and 1) controls the maximum
  independently checked projected equation residual, normalized to the larger
  of projected RHS norm and 0.01 times original vertex norm. This differs from
  a bound on W or optical observables.

``HSEX_REDUCED_TARGET_CHI_ERROR`` reports relative Frobenius errors of each
fixed-target contribution to the polarization matrix. ``converged=0`` and
status 2 explicitly report a rank-cap/nonconvergence result, not a successful
W approximation. Timings separate diagnostic SVD/setup, independent CG,
shared-space construction and independent Hpsi residual checks. Only the
selected target's MPI owner computes the comparison; other ranks wait after
collecting occupied states. The diagnostic replicates all-k occupied states
and materializes its selected RHS and solutions. It is not a distributed,
bounded-memory production W solver or a measurement of full-W speedup.

Within the fixed-target-k diagnostic, ``yn_hsex_reduced_symmetry='y'``
(default ``'n'``) additionally groups selected q points under validated
little-group operations of the target k. This first implementation discovers
positive fractional-axis permutations with zero translation, preserving the
cell metric, real grid, electronic/q meshes and species-labelled atomic
positions. It checks occupied-subspace covariance, occupied-energy
intertwining and actual Hamiltonian covariance on two trial vectors per
nonidentity operation. Individual orbital gauges are not copied.

Only representative q RHS are passed to the common response-space solver;
full target polarization blocks are restored by reciprocal-G permutations.
The independently computed all-q CG reference also checks symmetry-only
restoration; a relative Frobenius error greater than ``1e-6`` rejects the
diagnostic. The spatial covariance tolerances are ``1e-6`` for projectors,
``1e-7`` Ha for occupied-energy intertwining, and ``1e-7`` for relative
Hamiltonian covariance. The latter probes are diagnostic checks, not a proof
of full-operator invariance; the independent all-q restoration check is required.

The electronic GS still uses the full k mesh with ``yn_symmetry='nnn'``.
This option does not yet build a global irreducible-k W calculation and does
not include fractional translations, sign-changing rotations, time reversal,
SOC or a driven nonequilibrium Hamiltonian. Images within the selected q set
are explicitly reconstructed without extra star weights or q/-q factors.
``HSEX_REDUCED_SYMMETRY_COUNTS`` records full and representative sizes.
Solution errors/residuals refer only to representative RHS; target-chi errors
cover all selected q. Shared-H counts include basis and representative residual
checks; add the separately reported symmetry ``H_probes`` for total H actions.
``SYMMETRY_CG`` records representative CG solve-only costs accumulated during
the all-q reference, not a separately timed complete symmetry-only pipeline.
The reported shared build time conservatively includes full-reference chi
contractions and reconstruction/error diagnostics as well as candidate work.

An opt-in full finite-k W route is available with
``hsex_w_solver='reduced'``, ``yn_hsex_prepare_w='y'`` and
``hsex_reduced_target=0``. It publishes the normal W after all k/q contributions
have been assembled. This is an explicitly approximate equilibrium scalar
closed-shell CPU GS route, with k-only MPI, full uniform k weights and no
symmetry reduction of the GS itself. Optical head/wings use the existing
uncompressed analytic-velocity Sternheimer path.

``hsex_reduced_maxrank`` and ``hsex_reduced_tol`` govern each shared response
solve. ``hsex_reduced_batch`` (default 4) bounds the number of representative
q points per solve. ``yn_hsex_reduced_symmetry='y'`` enables the validated
little-group permutation maps described above. Only occupied source states
are gathered, but their full k manifold is replicated on each rank; RHS
storage is bounded by q batches. Large-k distributed source streaming is not
implemented in this route.

Response-space status 2 (rank exhaustion or stagnation) is accepted and
explicitly counted as unfinished in this mode; other solver errors or
nonfinite outputs reject W. Thus publication does not certify orbital-response
residual convergence. Validate rank/batch choices using the resulting W and
physical observables before production use. Finite-temperature, spinor,
nonthermal W updates and GPU are not supported by this route.

For a controlled comparison set ``yn_hsex_reduced_reference='y'`` (default
``'n'``). The same in-memory GS/Hamiltonian first generates a hybrid/dense
reference ``hsex-reference.bin``, followed by the reduced ``hsex-w.bin``.
Both files use identical GS metadata. The comparison has an additional
reference-computation cost and does not change the propagated-orbital count.
Use fresh scratch directories. This flag is restricted to the reduced GS
solver. No Python is involved in screening, MPI distribution or W output.

The rank384, representative-q batch4 and internal-symmetry setting has been
accepted for the validated Si Nr12³/Nk=Nq4³ paired RT comparison. Reusable
inputs are provided in ``samples/hsex_reduced_w_si/``. They select the reduced
solver explicitly and disable extra reference generation during ordinary use.
Use the paired finite-window spectrum as the accuracy baseline for further
optimization; acceptance in this case does not certify other materials or
strict response-residual convergence. Current small-grid performance remains
slower than the optimized hybrid reference.

These additional ``&functional`` settings control internal screening.

* ``hsex_w_qgrid`` defaults to ``0,0,0``, which selects the electronic k mesh.
  Each explicit dimension must divide the corresponding k mesh dimension.
* ``hsex_w_boxes`` defaults to 6 auxiliary boxes per axis. For GS preparation
  it must divide each real-space grid dimension. RT uses the initial W box layout.
* ``hsex_w_cutoff`` and ``hsex_w_eta`` default to 3 Ha and 0.001 Ha,
  respectively. Explicit values use the energy unit selected by ``unit_system``.
* ``hsex_w_head_tol`` and ``hsex_w_eta_tol`` are relative acceptance
  thresholds for small-q extrapolation and broadening convergence. Their
  defaults are 0.05 and 0.02, respectively.
* ``hsex_screening_w`` selects a separately generated unpolarized PZ LDA
  screening file (HXL1) for TB-mBJ HSEX real-time propagation with
  ``theory='tddft_response'`` or ``'tddft_pulse'``. Default ``none``.
  The ordinary ``hsex-w.bin`` must still match the TB-mBJ GS reference. The
  independent file must use the same crystal, full k mesh, real-space grid,
  occupied count and box layout. Use identical pseudopotentials and screening
  settings. Initial density subtraction and TB-mBJ propagation remain based
  on the TB-mBJ GS. Simultaneous pump W updates/replacements are rejected.
* ``hsex_w_scale`` is a dimensionless diagnostic multiplier of the induced
  screened exchange ``-W(P-P0)``, default 1 and allowed range 0 to 1.
  Nondefault values require ``kli_mode='hsex'``. Set 0.5 or 0.7 to compare
  exchange strengths using the same GS and W. The scale applies consistently
  to the Hamiltonian, current and induced energy; stored W and dielectric
  diagnostics remain unscaled. HXC3 RT checkpoints preserve the scale and
  reject changes on restart; legacy HXC2 checkpoints require scale 1.

* ``yn_hsex_cohsex`` enables experimental full-W Delta COHSEX (default ``'n'``).
  With the one-spin projector P, the added operator is
  ``-s W(t) P(t) + s W0 P0 + (s/2) diag[W(t)-W0]``, where
  ``s=hsex_w_scale``. W0 and P0 remain the initial reference. Fixed W exactly
  recovers the existing induced screened exchange. COH is local; it has no
  extra explicit nonlocal-current term. The full-grid orbitals still propagate.
  The initial W must have one box per real-space grid point (cubic grid with
  ``hsex_w_boxes=num_rgrid(1)`` during W preparation). Coarse box diagonals
  cannot supply the point Coulomb hole and are rejected. Existing G cutoff
  and Gamma closure approximations remain. Use unpolarized HSEX RT.
  HXC4 checkpoints preserve initial and current W and P0; HXC2/HXC3 cannot
  restart this mode. The reported correction energy is a fixed-W functional,
  not a conserved energy when W changes. Match the equilibrium and updated-W
  solver, head and window conventions before interpreting pump-induced shifts.
  This first implementation does not include incremental-response or Woodbury
  acceleration. It requires a separately converged physical validation.

* ``hsex_gauge_diagnostic_interval`` is a nonnegative RT step interval
  (default 0). Initial/final HSEX boundary-image summaries are always printed;
  positive values also enable intermediate summaries. ``HSEX_GAUGE_BOUNDARY``
  reports label, step, tied-entry fraction, tied absolute-W fraction, tied
  squared-W fraction, tied absolute reference-exchange fraction, maximum image
  attenuation seen, and instantaneous reference-weighted attenuation. These
  are kernel diagnostics, not absorbed-energy fractions. This option changes
  logging only and requires unpolarized HSEX real-time propagation.

Periodic reference gauge links are used for finite vector potential. The
shortest point-pair images in the Born-von Karman supercell are selected with
the Cartesian lattice metric; equal-distance images are averaged. The
Hamiltonian, reference-energy constant, current and frozen-response derivatives
use the same image convention. The image cache is reconstructed from geometry
on restart, so no new checkpoint fields are needed. Finite-field trajectories
can change relative to an older executable with the nonperiodic reference
phase. This correction enforces periodic symmetry; it does not establish
strong-field or k-mesh convergence. Degenerate image averages can have modulus
below one at large vector potential, so their weight and absorption-energy
convergence must be checked before interpreting strong-field results.

Native hybrid functionals (development branch)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The following options refer to the SALMON2 ``pbeh40-rvv10-water-md``
development branch; they are not a claim of support in older releases.
They require the native hybrid build (``USE_HSE=ON``) and compatible Libxc.
Use ``--enable-scalapack`` when building for distributed complex LCFO
full diagonalization, and select ``lcfo_eigensolver='scalapack'`` in ``&dc``.

* ``xc='hse06'``: 25% short-range Fock exchange, with HSE06 semilocal terms.
* ``xc='pbe0'``: 25% full-range Fock exchange, 75% PBE exchange and PBE correlation.
* ``xc='pbeh40'``: 40% full-range Fock exchange, 60% PBE exchange and PBE correlation.
* ``xc='pbeh40_rvv10'``: PBEh(40) plus rVV10 nonlocal correlation, without scaling
  the rVV10 contribution by the exchange fraction.

These native paths are distinct from requesting an arbitrary Libxc hybrid
through the generic Libxc interface. The tested PBE0 response path uses periodic,
unpolarized, fixed-ion systems and real-space propagation after DC-LCFO
reconstruction. Each functional requires its own compatible GS data; the
reader validates the saved functional name, fraction and Coulomb radius.

The following controls belong to ``&functional``:

.. list-table:: Native hybrid controls
   :header-rows: 1
   :widths: 28 15 57

   * - Input
     - Default
     - Meaning
   * - ``pbeh_coulomb_radius``
     - ``0d0``
     - Coulomb truncation radius for PBE0/PBEh, in the input length unit.
       Zero selects half the shortest Born-von Karman cell side. A finite radius
       is a numerical approximation, not part of the global hybrid definition.
   * - ``hse_omega``
     - 0.11 bohr^-1
     - HSE screening parameter; explicit input uses the inverse input length unit.
       It does not screen the PBE0/PBEh exchange kernel.
   * - ``exx_mlwf_interval``
     - ``10``
     - MLWF update interval.
   * - ``exx_mlwf_maxiter``
     - ``200``
     - Maximum localization iterations.
   * - ``exx_mlwf_tolerance``
     - ``1d-6``
     - Localization convergence tolerance.
   * - ``exx_mlwf_radius``
     - ``0d0``
     - Fixed spherical support radius in the input length unit. Positive values
       take priority over adaptive support; insufficient retained norm gives a warning.
   * - ``hse_lcfo_wf_radius``
     - ``0d0``
     - LCFO RT source sphere radius in the input length unit: bohr for
       ``unit_system='a.u.'`` and angstrom for ``unit_system='A_eV_fs'``.
       Converted to bohr internally; zero retains full support.
   * - ``exx_mlwf_norm_fraction``
     - ``0d0``
     - Adaptive retained norm target. For example, .999 retains 99.9% of the norm
       when no positive fixed radius is supplied. Zero disables adaptive support.
   * - ``exx_local_fft``
     - ``'auto'``
     - Local support convolution selection: ``'auto'`` or ``'off'``.
   * - ``exx_local_backend``
     - ``'cpu'``
     - Compact-support exchange backend: ``'cpu'`` or experimental ``'cufft'``
       (case-insensitive). The GPU option requires a build with
       ``USE_EXX_CUFFT=ON``, NVIDIA HPC Fortran, ``USE_HSE=ON`` and
       ``USE_OPENACC=OFF``. Supported only for unshifted Gamma native hybrid
       orbitals (``nproc_k=1``), static SCF or fixed-ion RT, with
       ``exx_local_fft='auto'``, ``exx_mlwf_radius=0`` and an adaptive norm
       fraction strictly between zero and one. Each MPI rank uses its
       OpenACC-selected device; assign GPUs explicitly using the scheduler,
       ``CUDA_VISIBLE_DEVICES`` and/or ``ACC_DEVICE_NUM``. Other work and MPI
       communication remain on the CPU. GPU validation is required on the
       target system; selecting this option does not certify accuracy or speed.
   * - ``exx_kpoint_backend``
     - ``'cpu'``
     - Full k-mesh exchange convolution backend: ``'cpu'`` or experimental
       ``'cufft'`` (case-insensitive). Requires the same GPU build options as
       ``exx_local_backend``. Native HSE06, PBE0 and PBEh(40), including the
       rVV10 variant, share this exchange path. Requires an orthorhombic grid,
       a full uniform k mesh with more than one point, k-only MPI, fixed ions
       and fully occupied spin pairs. DC/LCFO, localized support, fractional or
       extra-state sources and Wannier snapshots are unsupported. rVV10 remains
       a separate correlation calculation. GPU packing, k-mesh FFT, discrete kernel
       multiplication and unpacking share resident plans and constants.
       Density construction, MPI and action BLAS remain on the CPU. Control
       row-tile size with ``hse_block_rows``; ``exx_gpu_batch_size`` is for the
       compact Gamma backend only. Real GPU validation is still required.
   * - ``exx_gpu_batch_size``
     - ``8``
     - Positive maximum number of selected compact target columns per spatial
       worker's cuFFT call. Larger batches increase GPU workspace. This does
       not change the support target or exchange pair selection.
   * - ``yn_exx_dc_mlwf``
     - ``'n'``
     - Whether to localize within DC fragments. The default uses full-support
       canonical exchange within each buffered periodic fragment.
   * - ``exx_pre_scf_threshold``
     - Automatic
     - Omission selects ``1d-4`` for supported fresh static hybrid GS and zero
       otherwise. Explicit zero disables PBE initialization. A positive value
       is a threshold in the selected density residual, not the final accuracy.
   * - ``exx_pre_scf_steps``
     - ``3``
     - Required consecutive qualifying warm-up iterations.
   * - ``exx_ace_support``
     - ``'occupied'``
     - ``'source'`` builds ACE using compact MLWF support and requires adaptive
       support in fixed-ion native RT; it is not a moving-ion setting.
   * - ``exx_pair_screening``
     - ``'off'``
     - HSE short-range pair screening: ``'off'``, ``'diagnose'`` or ``'on'``.
       Not combined with source-support ACE.
   * - ``exx_pair_tolerance``
     - ``0d0``
     - Nonnegative pair-screening error budget; only applicable with its supported
       HSE screening mode. It is not a bound on final spectral error.
   * - ``rvv10_b``, ``rvv10_c``
     - ``5.3d0``, ``0.0093d0``
     - rVV10 parameters for ``pbeh40_rvv10``. The b=5.3 choice follows the
       water-oriented PBEh(40)+rVV10 prescription, rather than the original
       rVV10 b=6.3 prescription. These are dimensionless.
   * - ``rvv10_nq``
     - ``32``
     - Kernel interpolation channels (8 to 128).
   * - ``rvv10_fft``
     - ``'ffte'``
     - Distributed FFT backend: ``'ffte'`` or ``'fftw'``.

**hse_q_reduction(3)**
  Default: ``1, 1, 1``. Integer reduction factors for the momentum-transfer
  grid used by the HSE06 exchange operator. Each factor must be positive and
  divide the corresponding ``num_kgrid`` component. All target k points remain
  present. For each target k, the exchange sum uses k-q source orbitals on the
  reduced q mesh, with its normalized quadrature weights.

  ``2, 2, 2`` reduces the number of q points by eight. Supported with integer
  occupations, a full unreduced uniform k mesh, non-DC CPU calculations and
  k-only MPI. ACE and learned ACE support this setting, including nonorthogonal
  cells. Nonunit factors cannot be combined with SR/Wannier localization,
  fractional occupations, symmetry reduction, DC or cuFFT. The default full-q
  behavior is unchanged. Use matching GS and RT settings and test q convergence.

  The implementation retains full-k wavefunctions, prediction histories and
  density-tile communication buffers. Its smaller independent k FFTs do not
  guarantee an eightfold exchange or overall speedup. With downsampling,
  ``hse_fft_layout='auto'`` uses strided FFTs. Learned ACE restart data record
  the factors and require them to remain unchanged.

The FFT selector strings ``rvv10_fft`` and ``hse_fft_layout`` are case-insensitive.
Earlier development versions read ``hse_lcfo_wf_radius`` as bohr regardless of
``unit_system``. For old ``A_eV_fs`` inputs, convert those radii from bohr to
angstrom before reuse; atomic-unit and zero-radius inputs are unchanged.
``variables.log`` reports the converted internal radius in bohr.

The legacy ``hse_mlwf_interval/maxiter/tolerance`` names are accepted as aliases;
conflicting explicit old/new values are rejected. Radius zero with adaptive
support disabled retains full orbital support.

DC-SCF evaluates rVV10 independently in each buffered periodic fragment.
Native full-system RT evaluates it from the reconstructed full-system density.
The RT orbitals remain represented on the real-space grid, not in an LCFO
propagation basis. GS thermal occupations do not imply a temperature-controlled
laser-excited RT calculation.

Conventional (non-DC) GS can initialize fixed-ion native real-space RT for
``pbe0``, ``pbeh40``, and ``pbeh40_rvv10``. Export the GS using
``write_gs_restart_data='wfn'`` and set RT ``directory_read_data`` to that
output directory, with ``yn_conventional_from_dcdft='n'`` and ``yn_restart='n'``.
The supplementary ``hybrid_gs.bin`` metadata must match the functional,
exchange/Coulomb/rVV10 settings, physical cell, grid, k points and occupations.
Generate fresh GS data; older data without this metadata are rejected.
MLWF and ACE are rebuilt as required at RT initialization, using the saved
real-space wavefunctions. Gamma permits spatial/orbital decomposition; dense
k meshes permit k-only MPI. The native symmetry route below permits
symmetry-reduced representatives with full exchange support. The route accepts
fixed occupied spin pairs and impulse or Acos2 excitation. RT continuation,
moving nuclei and simultaneous multi-k spatial decomposition are not enabled.
Full exchange support is the baseline for comparing energies. Gamma RT also
accepts adaptive MLWF support. Changing support relative to GS changes the
approximation and can introduce an initial transient; check against full support.

For the PBEh(40)+rVV10 water parameter choice, see the Methods of
`Evolution of Aqueous Electron with Varying Temperature
<https://chemrxiv.org/engage/api-gateway/chemrxiv/assets/orp/resource/item/62ab9df7f5524a36fb1528e8/original/evolution-of-aqueous-electron-with-varying-temperature.pdf>`_.
Complete PBE0 DC-GS and impulse/zero-field inputs are provided in
``samples/pbe0_h2`` of the corresponding SALMON2 branch.


Hybrid runtime feature selection (development branch)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

All runtime feature selectors below belong to ``&functional``. They are
case-insensitive, broadcast to all MPI ranks, and recorded in ``variables.log``.
The former ``SALMON_FACTOR_HISTORY``, ``SALMON_EXX_FFT_ORBITS``,
``SALMON_ACE_SHADOW_DIAGNOSTIC``, ``SALMON_ACE_EXPORT_FACTORS`` and
``SALMON_HSE_SR_*`` environment selectors are no longer read.

Without crystal symmetry, native full-support CPU dense-k exchange automatically
uses Hermitian real-space pairs. The upper triangle of the occupied density
matrix is Fourier transformed over the full k mesh. Conjugation supplies the
lower triangle when applying exchange to an arbitrary target orbital. Each FFT
direction transforms ``N_r*(N_r+1)/2`` pairs instead of ``N_r*N_r``. No symmetry
file is needed, and no q points are removed. The HSE/Coulomb kernel and its q=0
prescription are unchanged. Set ``exx_k_algorithm='reference'`` for comparisons.
This selection also applies to eligible full-support PBE0/PBEh40 native k-only
calculations. Crystal symmetry retains its existing route and
manual ``exx_k_algorithm='orbits'`` selector. Gamma, q-downsampled, GPU, Wannier and spatially
distributed exchange retain their existing implementations.

The three older switches ``yn_exx_fft_orbits``, ``yn_exx_k_pair_symmetry`` and
``yn_exx_spinor_pair_fft`` are accepted as explicit compatibility overrides of
auto. Omitted old switches are resolved internally; explicit ``'n'`` is retained.
With a manual new selector, conflicting old values are errors. Use one input
style at a time. The input log records the request, resolved flags and policy;
native initialization reports the actual selected algorithm and reason.

Explicit pair/orbits require eligible fixed-ion full-support native CPU k-only
exchange with all q points, integer occupations and DFT or fixed-ion RT. Scalar
pair additionally requires a dense k mesh and crystal symmetry off. SOC pair
retains the SOC HSE06 restrictions; orbits is scalar only. An unsupported manual
request fails rather than silently choosing another algorithm. Reference only
disables these native-k reuse routes; other physical/backend settings are not
changed. SR cutoffs, factor history and diagnostic settings remain independent.
These rules apply separately to GS and RT, with RT retaining the field-preserving
symmetry subgroup. Checkpoint format is unchanged.

.. list-table:: Hybrid feature defaults
   :header-rows: 1
   :widths: 35 15 50

   * - Input
     - Default
     - Meaning
   * - ``exx_factor_mode``
     - ``'off'``
     - ``'off'``, ``'strict'`` (exact endpoint history), or ``'learned'``
       (history-based prediction). Supported RSH Taylor4 also permits learned
       prediction; see :doc:`pbe0_rsh` for its restrictions.
   * - ``exx_k_algorithm``
     - ``'auto'``
     - Native k-exchange strategy: ``'auto'``, ``'reference'``, ``'pair'`` or
       ``'orbits'``. Normally omit this selector and the legacy exchange switches.
       Auto retains eligible scalar Hermitian pairs and uses the reference for
       SOC or unsupported layouts. Manual pair selects scalar Hermitian pairs
       without crystal symmetry, or all four full-pair SOC density blocks with
       existing SU(2) expansion. SOC pair performance is not yet certified on
       Fugaku, so it is not enabled automatically. Orbits selects existing
       scalar crystal FFT reuse and retains its mesh restrictions.
   * - ``yn_ace_shadow_diagnostic``
     - ``'n'``
     - Shadow comparisons within ``exx_surrogate_mode='trace'``.
   * - ``yn_ace_export_factors``
     - ``'n'``
     - Raw one-orbital H2 factor export within the surrogate trace.
   * - ``hse_sr_group_fft``
     - ``'off'``
     - ``'off'``, ``'direct'`` (group FFT without halo exchange), or ``'halo'``.
   * - ``hse_sr_radius``
     - ``0d0``
     - Positive group-FFT radius in the input length unit, converted internally
       to bohr. Requires group FFT and positive ``hse_sr_tolerance``.
   * - ``yn_hse_sr_wave_first``
     - ``'n'``
     - Wave-first SR route. Requires group FFT.
   * - ``yn_hse_sr_return_sum``
     - ``'y'``
     - Aggregate SR return contributions.
   * - ``yn_hse_sr_pair_symmetry``
     - ``'n'``
     - Conjugate-pair reuse for identical source and target sets. Requires
       wave-first and aggregated return.

Group FFT requires an MPI build. SR wave batches are fixed at 16; the former
``SALMON_HSE_SR_WAVE_BATCH`` selector is removed. This does not change the
separate compact GPU ``exx_gpu_batch_size`` input. Numerical SR localization
remains HSE-only.

Dense-k reuse requires CPU k-only MPI, all q points, an orthogonal cell and
cubic real-space and k meshes. Global hybrids additionally require fixed ions,
integer occupations, occupied-support ACE, no WF truncation, and
``yn_hse_wannier='n'`` on both reference and reuse paths. The retained group
must preserve the atoms and the RT field. Symmetry BOMD is unsupported.
PBE0/PBEh use the existing scalar ``pbeh_coulomb_radius`` and finite q=0
prescription; zero radius input selects the existing automatic radius. No
additional real-space cutoff approximation is introduced by FFT reuse.

For supported fresh static hybrid GS, omitted ``exx_pre_scf_threshold`` selects
``1d-4``. Three consecutive selected-density residuals below it trigger the
requested hybrid, resetting mixing history. The final ``threshold`` still
controls hybrid convergence, and ``nscf`` counts both stages. Explicit
``exx_pre_scf_threshold=0`` requests direct hybrid SCF. The automatic value is
zero for nonhybrids, RT/restart, MD/optimization, unsupported density
mixing/convergence, checkpoint/shutdown and diagnostic modes, and DC without
positive temperature. Explicit positive incompatible inputs remain errors.

DC-LCFO cache memory has no fixed budget or capacity input. Required bytes are
retained internally without routine capacity output. The former
``SALMON_LCFO_CACHE_MIB`` limit is removed. Allocation and I/O failures are
still reported. The cache only reconstructs the initial real-space orbitals;
RT does not evolve in a fixed LCFO subspace.


Learned ACE activation (development branch)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following integer inputs belong to ``&functional``:

.. list-table:: Learned ACE defaults
   :header-rows: 1
   :widths: 35 15 50

   * - Input
     - Default
     - Meaning
   * - ``exx_factor_history_frames``
     - ``3``
     - Retained exact factor frames. Only 3 is currently accepted.
   * - ``exx_factor_exact_interval``
     - ``8``
     - RT step interval between full exchange corrections after warm-up.
   * - ``exx_factor_n_teach``
     - ``8``
     - Number of accepted increment examples required before prediction.
   * - ``exx_factor_warmup_steps``
     - Automatic
     - Derived as ``(exx_factor_history_frames + exx_factor_n_teach - 1) * exx_factor_exact_interval``.
       Legacy input values are accepted but overwritten by this calculation.

Learned ACE is disabled by ``exx_factor_mode='off'`` (default). Set
``exx_factor_mode='learned'`` to predict factors, or ``'strict'`` to collect
exact endpoint history without prediction. Environment variables do not
activate prediction.
Warm-up is calculated automatically. For three history frames and the default
8 teacher examples, it is ten correction intervals (80 RT steps for interval 8).
The first example needs three retained factors and a new exact endpoint.
Every subsequent exact endpoint contributes one additional example.
Set ``exx_factor_n_teach`` to change the required number of examples.
It must be positive. Warm-up completion does not override alignment and fit checks.
Only accepted step endpoints enter history, not predictor/intermediate trials.
Intervening steps predict ACE factors after warm-up/history readiness; full
corrections also update the fit. Interval 8 is a tested starting recommendation,
not a material-independent accuracy guarantee. Forgetting remains pending.

The published route requires fixed-ion, non-DC HSE06, fixed fully occupied
spin pairs, ``propagator='hse_taylor4'``, predictor/corrector enabled,
pair screening off and Wannier snapshots off. Orbital-distributed history
requires ScaLAPACK. Gamma requires ``exx_mlwf_norm_fraction=1d0``, zero fixed
WF radius and source ACE with compatible SR settings. Multi-k permits a full
uniform mesh or symmetry-reduced representatives with all q points, k-only MPI,
``nproc_rgrid=1,1,1``, ``hse_sr_tolerance=0d0``,
``exx_mlwf_norm_fraction=0d0`` and occupied ACE. Numerical spatial SR
localization is not implemented for this multi-k route. Extra empty states
and a second Acos2 pulse are separate test-build extensions.

Gamma spatial-MPI example (ordinary system, grid and pseudo input also needed)::

   &functional
     xc='hse06'
     exx_factor_mode='learned'
     exx_factor_history_frames=3
     exx_factor_exact_interval=8
     exx_factor_n_teach=8
     exx_mlwf_norm_fraction=1d0
     exx_mlwf_radius=0d0
     exx_ace_support='source'
     hse_sr_tolerance=1d-3
     exx_local_fft='auto'
     exx_local_backend='cpu'
   /
   &propagation
     propagator='hse_taylor4'
     yn_predictor_corrector='y'
   /

Launch using the namelist configuration above::

   mpiexec -n 8 /path/to/salmon < inputfile > output.log

Inspect ``variables.log`` and ``FACTOR_HISTORY learned/step/predicted`` output.
Compare current, absorbed work and spectra against ``strict`` with the same
physical conditions. Predicted-ACE expectation energy is distinct from an
independent instantaneous full-exchange functional evaluation.

Numerical SR localization (development branch)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

HSE06 includes its screened exchange kernel regardless of numerical SR
localization. The extra kernel cutoff is off by default:
``hse_sr_tolerance=0d0``. A value in (0,1) selects R from
``erfc(hse_omega*R)=hse_sr_tolerance``. This dimensionless envelope is not
an energy/current/spectrum error bound. Smaller tolerance means larger R
and generally more work. ``1d-3`` is a tested starting setting.

.. list-table:: SR and support defaults in functional namelist
   :header-rows: 1
   :widths: 35 15 50

   * - Input
     - Default
     - Usage
   * - ``hse_sr_tolerance``
     - ``0d0``
     - Zero disables numerical cutoff; use 1d-3 for tested Gamma SR.
   * - ``exx_mlwf_radius``
     - ``0d0``
     - No fixed WF cutoff radius.
   * - ``exx_mlwf_norm_fraction``
     - ``0d0``
     - Norm selection disabled. Set 1d0 for full-support Gamma source ACE.
   * - ``exx_ace_support``
     - ``'occupied'``
     - Set source for this SR route.
   * - ``exx_local_fft``
     - ``'auto'``
     - Select compatible local/neighborhood FFT work.
   * - ``exx_local_backend``
     - ``'cpu'``
     - CPU SR implementation.

Use the Gamma example with ``exx_factor_mode='off'`` for ordinary ACE plus SR. Fraction 1 and radius 0 preserve full WF
support: WF truncation is not required. The learned Gamma adapter requires
fraction 1, source ACE and compatible SR settings; the example uses 1d-3.

This numerical SR route supports native fixed-ion Gamma HSE06 RT on CPU with
source-support ACE and compatible Cartesian spatial MPI. Neighbor ranks
exchange pair densities and overlap-save FFTs retain the rank's output region;
short periodic axes stay full length. This reduces FFT volume when the cell
and decomposition permit. MPI1 or a window covering the full cell retains
the uncut route. It is not a spherical cutoff of orbital integration.
Inspect ``EXX_SR``, ``EXX_SR WF-local/neighborhood pairs`` and
``EXX_SUPPORT_ACE accepted``. Report positivity/Hermiticity rejection and any
uncut fallback separately from SR timings. These RT examples do not certify
GS SR or GPU SR support.

.. _cval:

cval
^^^^

real(8), default=-1d0

   | Available for ``xc='TBmBJ'``.
   | Mixing parameter in Tran-Blaha meta-GGA exchange potential. If ``cval`` is set to a minus value, the mixing-parameter is evaluated by the formula in the original paper [Phys. Rev. Lett. 102, 226401 (2008)], :math:`\left\langle |\nabla \rho(\mathbf{r};t)| / \rho(\mathbf{r};t) \right\rangle`. However, note that the value may be different from that in all electron calculations.

.. _cname:

cname
^^^^^

.. _xname:

xname
^^^^^

character, default='none'

   | Available for ``theory='XXX'``.
   | XXX

.. _alibxc:

alibxc
^^^^^^

.. _alibx:

alibx
^^^^^

.. _alibc:

alibc
^^^^^

character, default='none'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Since version 1.1.0, exchange-correlation functionals in Libxc library (https://libxc.gitlab.io/) have been usable in SALMON. At present, usable functionals are limited to LDA and GGA. For periodic systems, meta-GGA functionals are usable as well. To specify the exchange-correlation potentials of Libxc library, there are two ways. If the exchange and correlation potentials are given separately, you need to specify both ``alibx`` and ``alibc`` separately. If the exchange and correlation potentials are given as a combined set, you need to specify ``alibxc``. We show below an example:
   |    &functional
   |       alibx = 'LDA_X'
   |       alibc = 'LDA_C_PZ'
   | Note that, the hybrid functionals (hybrid gga/mgga) are not supported.
   |
   | To use libxc libraries, ``--enable-libxc`` option must be added in excecuting configure. The available option of the exchange-correlation functionals are listed in the LibXC website. [See https://libxc.gitlab.io/functionals/]

.. _&rgrid:

&rgrid
------

.. _dl(3):

dl(3)
^^^^^

real(8), default=0d0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Spacing of real-space grids.
   | This cannot be used together with ``&rgrid/num_rgrid``.

.. _num_rgrid(3):

num_rgrid(3)
^^^^^^^^^^^^

integer, default=0

   | Available for the DFT/TDDFT based options of ``theory``.
   | Number of real-space grids for each direction.
   | This cannot be used together with ``&rgrid/dl``.

.. _&kgrid:

&kgrid
------

.. _num_kgrid(3):

num_kgrid(3)
^^^^^^^^^^^^

integer, default=1

   | Available for ``yn_periodic='y'`` in the DFT/TDDFT based options of ``theory``.
   | Number of k-points (grid points of k-vector) for each direction discretizing the Brillouin zone.

.. _dk_shift(3):

dk_shift(3)
^^^^^^^^^^^^

real(8), default=0d0

   | Available when ``yn_periodic='y'`` in the DFT/TDDFT based options of ``theory``.
   | Shift of the k-vector. For the x-axis (or a*-axis for nonorthogonal cells), the k-vector is sampled as  
   | k(1) = (dble(i1) - 0.5d0 + dk_shift(1)) / dble(num_kgrid(1)) - 0.5d0,  
   | where i1 ranges from 1 to num_kgrid(1), and similarly for other directions.

.. _file_kw:

file_kw
^^^^^^^

character, default='none'

   | Available for ``yn_periodic='y'`` in the DFT/TDDFT based options of ``theory``.
   | File name for a file that includes user specified k-points. This file will be read if ``num_kgrid`` is equal to 0 or negative values. The file should be described in the following format :
   |
   |   8     #(number of k-points)
   |   1   -0.50  -0.50  -0.50   0.1250   #(id, kx, ky, kz, weight)
   |   2   -0.50  -0.50   0.00   0.1250
   |   3   -0.50   0.00  -0.50   0.1250
   |   4   -0.50   0.00   0.00   0.1250
   |   5    0.00  -0.50  -0.50   0.1250
   |   6    0.00  -0.50   0.00   0.1250
   |   7    0.00   0.00  -0.50   0.1250
   |   8    0.00   0.00   0.00   0.1250

.. _yn_gamma_centered:

yn_gamma_centered
^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``yn_periodic='y'`` in the DFT/TDDFT based options of ``theory``.
   | Switch to include the Gamma point (k=0) explicitly in the k-point grid, instead of the standard off-Gamma (shifted) grid generated from ``num_kgrid``.
   | For a direction with odd ``num_kgrid(i)``, this option has no effect: the k-points and weights along that direction are identical to ``yn_gamma_centered='n'``.
   | For a direction with even ``num_kgrid(i)``, both zone-boundary points along that direction are also included (with their weights halved so that the total weight stays normalized), so the actual number of k-points along that direction becomes ``num_kgrid(i)+1``, not ``num_kgrid(i)``.
   | Because of this, when ``yn_gamma_centered='y'`` and one or more ``num_kgrid(i)`` are even, the total number of k-points can differ from the naive product ``num_kgrid(1)*num_kgrid(2)*num_kgrid(3)``. Take this into account when choosing ``&parallel/nproc_k``, since an unexpectedly-sized k-point set may not divide evenly across the k-parallel MPI ranks.
   | Options:
   |   ``'y'`` / enable (grid includes the Gamma point; k-point count becomes ``num_kgrid(i)+1`` along directions with even ``num_kgrid(i)``)
   |   ``'n'`` / disable (standard shifted grid, which avoids the Gamma point; k-point count along each direction is exactly ``num_kgrid(i)``)

.. /&tgrid:

&tgrid
------

.. _nt:

nt
^^

integer, Default=0

   | Available for 'dft_md' and TDDFT-based options of ``theory``.
   | Number of total time steps for real-time propagation.

.. _dt:

dt
^^

real(8), Default=0d0

   | Available for 'dft_md' and TDDFT-based options of ``theory``.
   | Time step size.

.. _gram_schmidt_interval:

gram_schmidt_interval
^^^^^^^^^^^^^^^^^^^^^

integer, default=-1

   | Available for TDDFT-based options of ``theory``.
   | Interval of a time step for the Gram-Schmidt orthonormalization of the orbitals during time evolution calculations. If this is set to a negative value, no Gram-Schmidt orthogonalization will be achieved. If this is set to zero, the Gram-Schumidt orthogonalization is carried out once at the initial step only. Usually this Gram-Schmidt orthogonalization is not necessary and should not be used.

.. _&propagation:

&propagation
------------

.. _n_hamil:

n_hamil
^^^^^^^

integer, default=4
   | Available for TDDFT-based options of ``theory``.
   | Order of the Taylor expansion adopted for the propagation operator.

.. _propagator:

propagator
^^^^^^^^^^

character, default=middlepoint

   | Available for TDDFT-based options of ``theory``.
   | Choice of the propagator in the time evolution calculation.
   | Options:
   |   ``middlepoint`` / Hamiltoinan at midpoint of two-times is used in the propagation if ``yn_predictor_corrector = 'y'``. Hamiltoian at the time :math:`t` is used if ``yn_predictor_corrector = 'n'``.
   |   ``aetrs`` / time-reversal symmetry propagator. [M.A.L. Marques, A. Castro, G.F. Bertsch, and A. Rubio, Comput. Phys. Commun., 151 60 (2003)].

.. _yn_predictor_corrector:

yn_predictor_corrector
^^^^^^^^^^^^^^^^^^^^^^

character, default='n'
   | Available for TDDFT-based options of ``theory``.
   | Switch of the predictor-corrector method of TDDFT.
   | For meta-GGA functionals (``xc='tbmbj'``), the predictor corrector is automatically used even with ``yn_predictor_corrector='n'``.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_fix_func:

yn_fix_func
^^^^^^^^^^^

character, default='n'
   | Available for 'dft_md' and TDDFT-based options of ``theory``.
   | Switch to fix the Hamiltonian during the time evolution, i.e., ground state Hamiltonian is used during the time propagation (frozen Hamiltonian calculation). With this option, the output file sysname_rt_energy.data contains only two columns. The excitation energy (the 2nd column) is calculated from the sum of the single-particle energies.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _&scf:

&scf
----

.. _method_init_wf:

method_init_wf
^^^^^^^^^^^^^^

character, default='gauss'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | The generation method of the initial orbitals at the begening of the SCF iteration in DFT calculations. For a stable calculation of very large systems, multiple gaussian functions are preferred for a stable calculation.
   | Options:
   |   ``gauss`` / single gauss function per orbital centered at a position determined by random numbers
   |   ``gauss2`` / two gauss functions per orbital centered at positions determined by random numbers
   |   ``gauss3`` / three gauss functions per orbital centered at positions determined by random numbers
   |   ``gauss4`` / four gauss functions per orbital centered at positions determined by random numbers
   |   ``gauss5`` / five gauss functions per orbital centered at positions determined by random numbers
   |   ``gauss10`` / ten gauss functions per orbital centered at positions determined by random numbers
   |   ``random`` / a random number is assigned at each real-space grid point of orbitals

.. _method_init_density:

method_init_density
^^^^^^^^^^^^^^^^^^^

[Trial] character, default='wf'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Specifying how to generate the initial density to start the SCF iteration in the DFT calculation.
   | Options:
   |  ``wf`` / generate from the initial wavefunctions (cf. ``method_init_wf``).
   |  ``pp`` / generate from a superposition of the pseudo-atom densities. Supported for limited formats of pseudopotentials ('KY' and 'UPF').
   |  ``pp_magdir`` / ``pp`` mode but with an initial spin polarization specified by ``magdir_atom``. This option is for spin-polarized systems.
   |  ``read_dns_cube`` / read the initial density from ``dns.cube`` file (Gaussian cube file format). The definition of r-grid & cell coordinate should be consistent.

.. _magdir_atom:

magdir_atom
^^^^^^^^^^^

[Trial] real(8), default=0d0, 0d0, 0d0, ...

   | Available when ``method_init_density=pp_magdir`` is specified.
   | The array of initial values for the spin polarization at the respective atoms. 

.. _iseed_number_change:

iseed_number_change
^^^^^^^^^^^^^^^^^^^

integer, default=0

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Change a seed of random numbers that are used to generate initial orbitals. The value specified by this parameter is added to the seed.

.. _nscf:

nscf
^^^^

integer, Default=300

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Number of maximum SCF iterations in the DFT calculation.

.. _method_min:

method_min
^^^^^^^^^^

character, Default='cg'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Method for updating orbitals in the SCF iteration. At present only confjugate gradient method is implemented.
   | Options:
   |  ``cg`` / Conjugate-Gradient(CG) method

.. _ncg:

ncg
^^^

integer, default=4

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Number of interations of conjugate-gradient method in the SCF iteration.

.. _ncg_init:

ncg_init
^^^^^^^^

integer, default=4

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Number of interations of conjugate-gradient method for the first SCF step.

.. _method_mixing:

method_mixing
^^^^^^^^^^^^^

character, default='broyden'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Method to update density/potential in the scf iteration.
   | Options:
   |  ``simple`` / Simple mixing method for the density
   |  ``simple_potential`` / Simple mixing method for the potential
   |  ``simple_dm`` / Simple mixing method for the spin density matrix (available when ``yn_spinorbit='y'``)
   |  ``broyden`` / modified Broyden method for the density
   |  ``pulay`` / Pulay method for the density

.. _mixrate:

mixrate
^^^^^^^

real(8), default=0.5d0

   | Available for ``method_mixing='simple'``, ``method_mixing='simple_potential'``, or ``method_mixing='simple_dm'`` in 'dft' and 'dft_md' options of ``theory``.
   | Mixing ratio for simple mixing.

.. _nmemory_mb:

nmemory_mb
^^^^^^^^^^

integer, default=8

   | Available for ``method_mixing='broyden'`` in 'dft' and 'dft_md' options of ``theory``.
   | Number of previous densities to be stored in the SCF iteration using the modified Broyden method. This must be less than 21.

.. _alpha_mb:

alpha_mb
^^^^^^^^

real(8), default=0.75d0

   | Available for ``method_mixing='broyden'`` in 'dft' and 'dft_md' options of ``theory``.
   | A parameter of the modified Broyden method.

.. _nmemory_p:

nmemory_p
^^^^^^^^^

integer, default=4

   | Available for ``method_mixing='pulay'`` in 'dft' and 'dft_md' options of ``theory``.
   | Number of previous densities to be stored in the SCF iteration using the Pulay method.

.. _beta_p:

beta_p
^^^^^^

real(8), default=0.75d0

   | Available for ``method_mixing='pulay'`` in 'dft' and 'dft_md' options of ``theory``.
   | A parameter of the mixing rate of the Pulay method.

.. _yn_auto_mixing:

yn_auto_mixing
^^^^^^^^^^^^^^

character, default='n'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Switch to change the mixing rate automatically (i.e. automatic adjustments of ``mixrate``/``alpha_mb``/``beta_p``)
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _update_mixing_ratio:

update_mixing_ratio
^^^^^^^^^^^^^^^^^^^

real(8), default=3.0d0

   | Available for ``yn_auto_mixing='y'`` in 'dft' and 'dft_md' options of ``theory``.
   | Threshold for the change of the mixing rate in ``yn_auto_mixing='y'`` option. The mixing-rate is reduced to half when the ratio of the density differences between the current and previous iteration steps is larger than ``update_mixing_ratio``.

.. _yn_subspace_diagonalization:

yn_subspace_diagonalization
^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='y'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Switch for the subspace diagonalization during SCF iterations.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _convergence:

convergence
^^^^^^^^^^^

character, default='rho_dne'

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Specify a quantity that is used for convergence check of the SCF iteration.
   | Options:
   |   ``'rho_dne'``/ Convergence is checked by sum_ix|rho(ix,iter)-rho(ix,iter-1)|dx/N. N is ``&system/nelec``.
   |   ``'norm_rho'``/ Convergence is checked by the square of the norm of the density difference, ||rho_iter(ix)-rho_iter-1(ix)||\ :sup:`2`\=sum_ix|rho(ix,iter)-rho(ix,iter-1)|\ :sup:`2`\.
   |   ``'norm_rho_dng'``/ Convergence is checked by ||rho_iter(ix)-rho_iter-1(ix)||\ :sup:`2`\/(number of grids). "dng" means "devided by number of grids".
   |   ``'norm_pot'``/ Convergence is checked by ||Vlocal_iter(ix)-Vlocal_iter-1(ix)||\ :sup:`2`\, where Vlocal is Vh + Vxc + Vps_local.
   |   ``'pot_dng'``/ Convergence is checked by ||Vlocal_iter(ix)-Vlocal_iter-1(ix)||\ :sup:`2`\/(number of grids).

.. _threshold:

threshold
^^^^^^^^^

real(8), default=1d-17 [a.u.] (for ``convergence='rho_dne'``) and -1 (for other options of ``convergence``))

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Threshold of convergence that is specified by ``convergence`` keyword.

.. _nscf_init_redistribution:

nscf_init_redistribution
^^^^^^^^^^^^^^^^^^^^^^^^

integer, default=10

   | Available for 'dft' and 'dft_md' options of ``theory``.
   | Number of initial iterations during which a redistribution of the occupation number is suppressed in the finite temperature calculation.

.. _nscf_init_no_diagonal:

nscf_init_no_diagonal
^^^^^^^^^^^^^^^^^^^^^

integer, default=10

   | Available for ``&scf/yn_subspace_diagonalization='y'`` in 'dft' option of ``theory``.
   | Number of initial iterations during which the subspace diagonalization will not be carried out.

.. _nscf_init_mix_zero:

nscf_init_mix_zero
^^^^^^^^^^^^^^^^^^

integer, default=-1

   | Available for 'dft' option of ``theory``.
   | The density will not be mixed (i.e. fixed) during the given number of the SCF iteration, that is, orbitals are optimized without updating the density.

.. _conv_gap_mix_zero:

conv_gap_mix_zero
^^^^^^^^^^^^^^^^^

real(8), default=99999d0

   | Available if ``nscf_init_mix_zero`` is positive value in the 'dft' option of ``theory``.
   | Specify a condition to quit the fixed density iteration forced by ``step_initial_mix_zero`` option. Mixing of the density will start after the band-gap energy exceeds this parameter for consecutive five SCF iteration steps.

.. _yn_preconditioning:

yn_preconditioning
^^^^^^^^^^^^^^^^^^^^^^^

character, Default='n'

   | Available for ``theory='dft'``.
   | Switch for preconditioning. The low-filter preconditioner is used when ``&scf/yn_preconditioning='y'``.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _alpha_pre:

alpha_pre
^^^^^^^^^^^^^^^^^^^^^^^

real(8), Default=0.6d0

   | Available for ``theory='dft'``.
   | The certain factor used in preconditioning.

.. _&emfield:

&emfield
--------

.. _trans_longi:

trans_longi
^^^^^^^^^^^

character, default='tr'

   | Available for ``yn_periodic='y'`` in 'maxwell' and TDDFT based options of ``theory``.
   | Specify the treatment of the polarization in the time evolution calculation.
   | Options:
   |   ``'tr'`` / Transverse
   |   ``'lo'`` / Longitudinal
   |   ``'2d'`` / 2D maxwell-TDDFT (2D approximation) method (for more details, see ``film_thickness`` of &maxwell)

.. _ae_shape1:

ae_shape1
^^^^^^^^^

.. _ae_shape2:

ae_shape2
^^^^^^^^^

character, Default='none'

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Envelope shape of the first/second pulse. 'Acos2' indicates a cosine square envelope for vector potential, and 'Ecos2' a cosine square envelope for electric field.
   | Options:
   |   ``'impulse'`` / A weak impulsive field is applied at :math:`t=0`. This will be used to explore linear response properties. The magnitude of the impulse can be specified by ``e_impulse``.
   |   ``'Acos2'`` / Envelope of cos\ :sup:`2`\ for a vector potential.
   |   ``'Acos3'`` / Envelope of cos\ :sup:`3`\ for a vector potential.
   |   ``'Acos4'`` / Envelope of cos\ :sup:`4`\ for a vector potential.
   |   ``'Acos6'`` / Envelope of cos\ :sup:`6`\ for a vector potential.
   |   ``'Acos8'`` / Envelope of cos\ :sup:`8`\ for a vector potential.
   |   ``'Ecos2'`` / Envelope of cos\ :sup:`2`\ for an electric field.
   |   ``'Asin2cos'`` [Trial] / Envelope of sin\ :sup:`2`\ with cosine type oscillation for a vector potential.
   |   ``'Asin2_cw'`` [Trial] / Envelope of sin\ :sup:`2`\ at the beginning and continuous wave after that for a vector potential (for 'ae_shape1' only).
   |   ``'input'`` [Trial] / read the vector potential as a numerical table with ``file_input1`` option (for 'ae_shape1' only).
   |   ``'none'`` / no incident field is applied.
   |
   | If 'Ecos2' is adopted, 'phi_cep1' must be chosen either 0.75 or 0.25, since otherwise the time integral of the electric field (vector potential at the end of the pulse) does not vanishi. There is no such restriction for 'Acos2' pulses.
   |
   | For ``yn_periodic='n'``, available choices are limited to ``'impulse'``, ``'Acos2'``, and ``'Ecos2'``.

.. _file_input1:

file_input1
^^^^^^^^^^^

character, default=''

   | Available if ``ae_shape1='input'`` is specified and ``theory='tddft_pulse'``.
   | Name of an input file that contains user-defined vector potential. The file must be a numerical table separated by blank, having four columns; the first column is time and second to fourth columns are Ax/c, Ay/c, Az/c, repsectively. All the quantities are written using the units specified by ``unit_system``. '#' and '!' may be used for a comment line.
   | Note that a linear interpolation will be applied when the time step differs from that used in the calculation.

.. _e_impulse:

e_impulse
^^^^^^^^^

real(8), Default=1d-2 a.u.

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Magnitude of the impulse in the impulsive perturbation. This valiable has the dimention of momentum, energy*time/length.

..
  #(commented out: not implemented yet)
  #- **t_impulse**
  #   | Available for ``theory='XXX'``.
  #   not yet implemented XXX
..

.. _E_amplitude1:

E_amplitude1
^^^^^^^^^^^^

.. _E_amplitude2:

E_amplitude2
^^^^^^^^^^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Maximum amplitude of electric field for the first/second pulse. This valiable has the dimension of electric field, energy/(length*charge). This cannot be set with ``&emfield/I_wcm2_1`` (``I_wcm2_2``) simultaneously.

.. _I_wcm2_1:

I_wcm2_1
^^^^^^^^

.. _I_wcm2_2:

I_wcm2_2
^^^^^^^^

real(8), default=-1d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Maximum intensity (W/cm\ :sup:`2`\) of the first/second pulse. This valiable cannot be set with ``&emfield/E_amplitude1`` (``E_amplitude2``) simultaneously. For this quantity, a unit of W/cm\ :sup:`2`\ is adopted irrespective of ``&units\unit_system``.

.. _tw1:

tw1
^^^

.. _tw2:

tw2
^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Duration of the first/second pulse (edge-to-edge time length).
   | Note that this is not the FWHM duration.

.. _omega1:

omega1
^^^^^^

.. _omega2:

omega2
^^^^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Mean photon energy (average frequency multiplied by the Planck constant) of the first/second pulse.

.. _epdir_re1(3):

epdir_re1(3)
^^^^^^^^^^^^

.. _epdir_re2(3):

epdir_re2(3)
^^^^^^^^^^^^

real(8), default=1d0, 0d0, 0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Real part of the polarization unit vector for the first/second pulse.

.. _epdir_im1(3):

epdir_im1(3)
^^^^^^^^^^^^

.. _epdir_im2(3):

epdir_im2(3)
^^^^^^^^^^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Imaginary part of the polarization unit vector for the first/second pulse. Using both real 'epdir_re1' and imaginary 'epdir_im1' parts of the polarization vector, circularly and general ellipsoidary polarized pulses may be described.

.. _phi_cep1:

phi_cep1
^^^^^^^^

.. _phi_cep2:

phi_cep2
^^^^^^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Carrier envelope phase of the first/second pulse. It specifies the CEP in unit of :math:`2\pi`.

.. _t1_t2:

t1_t2
^^^^^

real(8), default=0d0
   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Time-delay between the first and the second pulses.

.. _t1_start:

t1_start
^^^^^^^^

real(8), default=0d0

   | Available for 'maxwell' and TDDFT based options of ``theory``.
   | Shift the starting time of the first pulse. (this is not available for multiscale option).

.. _num_dipole_source:

num_dipole_source
^^^^^^^^^^^^^^^^^

integer, default=0

   | Available for TDDFT based options of ``theory``.
   | Number of radiation sources to mimic optical near fields. Maximum number is ``2``.

.. _vec_dipole_source(3,num_dipole_source):

vec_dipole_source(3,num_dipole_source)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for TDDFT based options of ``theory``.
   | Dipole vectors of the radiation sources mimicing optical near fields.

.. _cood_dipole_source(3,num_dipole_source):

cood_dipole_source(3,num_dipole_source)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for TDDFT based options of ``theory``.
   | Coordinates of the radiation sources mimicing optical near fields.

.. _rad_dipole_diele:

rad_dipole_diele
^^^^^^^^^^^^^^^^

real(8), default=2d0 [a.u.]

   | Available for TDDFT based options of ``theory``.
   | Radii of dielectric spheres of the radiation sources mimicing optical near fields.

.. _&singlescale[Trial]:

&singlescale[Trial]
-------------------

.. _method_singlescale:

method_singlescale
^^^^^^^^^^^^^^^^^^

character, default='3d'

   | Available for ``theory='single_scale_maxwell_tddft'``.
   | Type of single-scale Maxwell-TDDFT method.
   | Options:
   | ``'3d'`` / 3-dimensional FDTD + TDDFT
   | ``'1d'`` / 1-dimensional FDTD (along the z axis) + TDDFT
   | ``'1d_fourier'`` / ``'1d'`` with 3D Fourier component of the vector potential

.. _cutoff_G2_emfield:

cutoff_G2_emfield
^^^^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='single_scale_maxwell_tddft'``.
   | Cutoff energy of Fourier component of the vector potential when method_singlescale='1d_fourier'.

.. _yn_symmetrized_stencil:

yn_symmetrized_stencil
^^^^^^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``theory='single_scale_maxwell_tddft'``.
   | Switch to symmetrize the finite differences for the product of vector potential and orbitals, :math:`(\nabla A(r) \cdot \psi(r))`. This option improves hermiticity of the Hamiltonian although computational cost increases.

.. _yn_put_wall_z_boundary:

yn_put_wall_z_boundary
^^^^^^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for DFT/TDDFT based options of ``theory``.
   | Option to put potential wall near the boundary planes at *z*\ =0 and *z*\ =``&system/al(3)``. This potential prevents electrons from crossing the *z*\ -boundary plane. In the single-scale Maxwell-TDDFT method, the electron density on the *z*\ -boundary plane harms the norm conservation of electrons due to the discontinuity of the vectorpotential. The wall is described using the square of cosine function.
   | Options:
   |   ``'y'`` / put the potential wall
   |   ``'n'`` / no potential wall

.. _wall_height:

wall_height
^^^^^^^^^^^

real(8), default=100.0 [eV]

   | Available for ``yn_put_wall_z_boundary='y'``.
   | The height of the potential wall.

.. _wall_width:

wall_width
^^^^^^^^^^

real(8), default=5.0 [Angstrom]

   | Available for ``yn_put_wall_z_boundary='y'``.
   | The width of the potential wall defined by the length from the potential peak (\ *z*\ =0 and *z*\ =``&system/al(3)``) to the edge.

.. _&multiscale:

&multiscale
-----------

.. _fdtddim:

fdtddim
^^^^^^^

[Trial] character, default='1d'

   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` and ``theory='maxwell_sbe'``
   | Dimension of macroscopic scale system (Maxwell(FDTD) calculation) in multiscale Maxwell-TDDFT method.
   | Options:
   | ``'3d'`` / 3-dimensional FDTD for macroscopic electromagnetism [currently not available]
   | ``'1d'`` / 1-dimensional FDTD (along the *x*\ -axis) for macroscopic electromagnetism

.. _nx_m:

nx_m
^^^^

integer, default=1

   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` and ``theory='maxwell_sbe'``
   | Number of macroscopic grid points inside materials for *x*\ -direction.

.. _ny_m:

ny_m
^^^^

integer, default=1

   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` and ``theory='maxwell_sbe'``
   | Number of macroscopic grid points inside materials for *y*\ -direction.

.. _nz_m:

nz_m
^^^^

[Trial] integer, default=1)

   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` or ``theory='maxwell_sbe'``
   | Number of macroscopic grid points inside materials for (\ *y*\ /\ *z*\ )-direction.

.. _hx_m:

hx_m
^^^^

real(8), default=0d0
   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` or ``theory='maxwell_sbe'``
   | Grid spacing of macroscopic coordinate for *x*\ -direction.
   | Variable ``hx_m`` is deprecated, and will be moved to ``&units/dl_em(1)``

.. _hy_m:

hy_m

.. _hz_m:

hz_m
^^^^

[Trial] real(8), default=0d0

   | Available for ``theory='multi_scale_maxwell_tddft'`` with ``yn_periodic='y'`` or ``theory='maxwell_sbe'``
   | Grid spacing of macroscopic coordinate for (\ *y*\ /\ *z*\ )-direction.
   | Variable ``hy_m`` and ``hz_m`` are deprecated, and will be moved to ``&units/dl_em(2:3)``

.. _nxvacl_m:

nxvacl_m
^^^^^^^^
integer, default=1/0

   | Available for ``theory='multi_scale_maxwell_tddft'`` or ``'maxwell_sbe'``
   | The parameter ``nxvacl_m`` will be replaced by ``nxvac_m`` and eventually removed in the future.

.. _nxvacr_m:

nxvacr_m
^^^^^^^^

integer, default=1/0

   | Available for ``theory='multi_scale_maxwell_tddft'`` or ``'maxwell_sbe'``
   | The parameter ``nxvacr_m`` will be replaced by ``nxvac_m`` and eventually removed in the future.

.. _nxvac_m(2):

nxvac_m(2)
^^^^^^^^
integer, default=0

   | Available for ``theory='multi_scale_maxwell_tddft'`` or ``'maxwell_sbe'``
   | Represents the number of vacuum cells between the edge of the material region and the computational boundary. The first element of the array represents the number of cells from the leftmost cell (ix=1) on the x-axis to the left boundary. The second element represents the number of cells from the rightmost cell on the x-axis to the right boundary.

nyvac_m(2)
^^^^^^^^
integer, default=0

   | Available for ``theory='multi_scale_maxwell_tddft'`` or ``'maxwell_sbe'``
   | Provides same functionality of ``nxvac_m(2)`` for y-direction.

nzvac_m(2)
^^^^^^^^
integer, default=0

   | Available for ``theory='multi_scale_maxwell_tddft'`` or ``'maxwell_sbe'``
   | Provides same functionality of ``nxvac_m(2)`` for z-direction.


.. _&maxwell:


&maxwell
--------

.. _al_em(3):

al_em(3)
^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | Size of simulation box in electromagnetic analysis.
   | Only two of ``al_em``, ``dl_em``, and ``num_rgrid_em`` must be set.

.. _dl_em(3):

dl_em(3)
^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'`` and  ``theory='multi_scale_maxwell_tddft'``.
   | Spacing of real-space grids in electromagnetic analysis.
   | Only two of ``al_em``, ``dl_em``, and ``num_rgrid_em`` must be set.

.. _num_rgrid_em(3):

num_rgrid_em(3)
^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'``.
   | Number of real-space grids in electromagnetic analysis.
   | Only two of ``al_em``, ``dl_em``, and ``num_rgrid_em`` must be set.

.. _at_em:

at_em
^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | Total time for electromagnetic analysis.
   | Two of ``at_em``, ``dt_em``, and ``nt_em`` must be set.
   | Otherwise, both ``at_em`` and ``nt_em`` or either of those must be set.
   | (For the latter, ``dt_em`` is automatically determined from CFL condition)

.. _dt_em:

dt_em
^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | Time step size for electromagnetic analysis.
   | If default is selected, this is automatically determined from CFL condition.

.. _nt_em:

nt_em
^^^^^

integer, default=0

   | Available for ``theory='maxwell'``.
   | Number of total time steps of time propagation in electromagnetic analysis.

.. _boundary_em(3,2):

boundary_em(3,2)
^^^^^^^^^^^^^^^^

character, default='default'

   | Available for ``theory='maxwell'`` and ``theory='multi_scale_maxwell_tddft'`` and ``theory='maxwell_sbe'``
   | Boundary condition in electromagnetic analysis. The first index(1-3 rows) corresponds to *x*\ , *y*\ , and *z* axes. The second index(1-2 columns) corresponds to bottom and top of the axes.
   | Options:
   | ``'abc'`` / absorbing boundary
   | ``'pec'`` / perfect electric conductor
   | ``'periodic'`` / periodic boundary
   |
   | If ``&system/yn_periodic='n'``, ``'default'``, ``'abc'``, and ``'pec'`` can be chosen, where ``'default'`` automatically chooses ``'abc'``. If ``&system/yn_periodic='y'``, ``'default'``, ``'abc'``, and ``'periodic'`` can be chosen, where ``'default'`` automatically chooses ``'periodic'``. | When ``theory='maxwell'``, perfectly matched layer(PML) is used for ``'abc'``.

.. _shape_file:

shape_file
^^^^^^^^^^

character, default='none'

   | Available for ``theory='maxwell'``.
   | Name of input shape file in electromagnetic analysis. The shape file can be generated by using ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _media_num:

media_num
^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'``  and ``theory='maxwell_sbe'``.
   | Number of media in electromagnetic analysis.

.. _media_type(:):

media_type(:)
^^^^^^^^^^^^^

character, default='vacuum'

   | Available for ``theory='maxwell'`` and ``theory='maxwell_sbe'``
   | ``media_type(n)`` spesifies type of n-th media in electromagnetic analysis.
   | Options:
   |   ``'vacuum'``
   |   ``'constant media'``
   |   ``'pec'``
   |   ``'lorentz-drude'``
   | If ``'lorentz-drude'`` is chosen, linear response calculation is feasible by setting ``&emfield/ae_shape1 or ae_shape2='impulse'``.
   |  Besides, in the case of  ``theory='maxwell_sbe'``, ``'multiscale'`` is also available.

.. _epsilon_em(:):

epsilon_em(:)
^^^^^^^^^^^^^

real(8), Default=1d0

   | Available for ``theory='maxwell'``, ``theory='maxwell_sbe'`` and for TDDFT based options of ``theory`` with ``trans_longi='2d'``.
   | For ``theory='maxwell'``, ``epsilon_em(n)`` spesifies relative permittivity of n-th media in electromagnetic analysis.
   | For TDDFT based options of ``theory`` with ``trans_longi='2d'``, the relative permittivity of the transparent media on both sides of the film is specified by ``epsilon_em(1)`` and ``epsilon_em(2)``, respectively.

.. _mu_em(:):

mu_em(:)
^^^^^^^^

real(8), default=1d0

   | Available for ``theory='maxwell'``.
   | ``mu_em(n)`` spesifies relative permeability of n-th media in electromagnetic analysis.

.. _sigma_em(:):

sigma_em(:)
^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``sigma_em(n)`` spesifies conductivity of n-th media in electromagnetic analysis.

.. _pole_num_ld(:):

pole_num_ld(:)
^^^^^^^^^^^^^^

integer, default=1

   | Available for ``theory='maxwell'``.
   | ``pole_num_ld(n)`` spesifies number of poles of n-th media, available for ``type_media(n)='lorentz-drude'`` in electromagnetic analysis.

.. _omega_p_ld(:):

omega_p_ld(:)
^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``omega_p_ld(n)`` spesifies plasma frequency of n-th media, available for ``type_media(n)='lorentz-drude'`` in electromagnetic analysis.

.. _f_ld(:,:):

f_ld(:,:)
^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``f_ld(n,m)`` spesifies m-th oscillator strength of n-th media, available for ``type_media='lorentz-drude'`` in electromagnetic analysis. The first index is the media ID whose maximum value is given by ``media_num``. The second index is the pole ID whose maximum value is given by ``pole_num_ld(n)``.

.. _gamma_ld(:,:):

gamma_ld(:,:)
^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``gamma_ld(n,m)`` spesifies m-th collision frequency of n-th media, available for ``type_media(n)='lorentz-drude'`` in electromagnetic analysis. The first index is the media ID whose maximum value is given by ``media_num``. The second index is the pole ID whose maximum value is given by ``pole_num_ld(n)``.

.. _omega_ld(:,:):

omega_ld(:,:)
^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``omega_ld(n,m)`` spesifies m-th oscillator frequency of n-th media, available for ``type_media(n)='lorentz-drude'`` in electromagnetic analysis. The first index is the media ID whose maximum value is given by ``media_num``. The second index is the pole ID whose maximum value is given by ``pole_num_ld(n)``.

.. _wave_input:

wave_input
^^^^^^^^^^

character, default='none'

   | Available for ``theory='maxwell'``.
   | If ``'source'``, the incident pulse in electromagnetic analysis is generated by the incident current source.

.. _ek_dir1(3):

ek_dir1(3)
^^^^^^^^^^

.. _ek_dir2(3):

ek_dir2(3)
^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | Propagation direction of the first/second pulse (\ *x*\ , *y*\ , and *z* directions). Each component must be 0d0 or 1d0.

.. _source_loc1(3):

source_loc1(3)
^^^^^^^^^^^^^^

.. _source_loc2(3):

source_loc2(3)
^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | Location of the incident current source of the first/second pulse. Note that the coordinate system ranges from ``-al_em/2`` to ``al_em/2`` for ``&system/yn_periodic='n'`` while ranges from ``0`` to ``al_em`` for ``&system/yn_periodic='y'``.

.. _gbeam_sigma_plane1(3):

gbeam_sigma_plane1(3)
^^^^^^^^^^^^^^^^^^^^^

.. _gbeam_sigma_plane2(3):

gbeam_sigma_plane2(3)
^^^^^^^^^^^^^^^^^^^^^

.. _gbeam_sigma_line1(3):

gbeam_sigma_line1(3)
^^^^^^^^^^^^^^^^^^^^
.. _gbeam_sigma_line2(3):

gbeam_sigma_line2(3)
^^^^^^^^^^^^^^^^^^^^

[Trial] real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``wave_input='source'``.
   | These input keywords specify the width of Gauss function, exp(-0.5(abs(r-r_0)/sigma)^2), applied for the incident current source to generate the first/second pulse. These input keywords work only when their values > 0.0d0. The center of the Gauss function, r_0, is specified by ``source_loc1/2``. ``gbeam_sigma_plane1/2`` specifies the width of 2D Gauss function (\ *xy*\ , *yz*\ , and *xz* planes). ``gbeam_sigma_line1/2`` specifies the width of 1D Gauss function (\ *x*\ , *y*\ , and *z* axes).

.. _obs_num_em:

obs_num_em
^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'``.
   | Number of observation points in electromagnetic analysis. From the obtained results, figure and animation files can be generated by using SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _obs_samp_em:

obs_samp_em
^^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'``.
   | Sampling time-step of the observation in electromagnetic analysis.
   | If default is selected, this is automatically determined.

.. _obs_loc_em(:,3):

obs_loc_em(:,3)
^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'``.
   | ``obs_loc_em(n,1:3)=x,y,z`` spesifies location of the n-th observation point in electromagnetic analysis. Note that the coordinate system ranges from ``-al_em/2`` to ``al_em/2`` for ``&system/yn_periodic='n'`` while ranges from ``0`` to ``al_em`` for ``&system/yn_periodic='y'``.

.. _obs_plane_ene_em(:,:):

obs_plane_ene_em(:,:)
^^^^^^^^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'``.
   | ``obs_loc_em(n,:)=energy1,energy2,energy3,...`` spesifies energy value of the n-th observation point in electromagnetic analysis. At the spesified energies, Fourier-transformed spatial distributions on the xy, yz, and xz plans are outputed. This input keyword must be larger than 0.

.. _yn_obs_plane_em(:):

yn_obs_plane_em(:)
^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='maxwell'``.
   | Spesify whether or not to generate output of the electrmagnetic fields on the planes (\ *xy*\ , *yz*\ , and *xz* planes) for n-th observation point. This option must be ``'y'`` for generating animation files by using ``FDTD_make_figani`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _yn_obs_plane_integral_em(:):

yn_obs_plane_integral_em(:)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='maxwell'``.
   | Specify whether or not to generate output of the spatial integration of electromagnetic fields on the planes (\ *xy*\ , *yz*\ , and *xz* planes) for n-th observation point.
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _yn_wf_em:

yn_wf_em
^^^^^^^^

character, default='y'

   | Available for ``theory='maxwell'``.
   | Switch of a window function for linear response calculation.
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _film_thickness:

film_thickness
^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for TDDFT based options of ``theory`` with ``trans_longi='2d'``.
   | Thickness of the film for the 2D maxwell-TDDFT (2D approximation) method [S. Yamada and K. Yabana, PRB 103, 155426 (2021)].
   | For a slab system, ``film_thickness`` should be set to the side length of the calculation cell, i.e., the thickness of the slab plus the length of the vacuum region [S. Yamada et al., PRB 98, 245147 (2018)].
   | The relative permittivity of the transparent media on both sides of the film can be specified by ``epsilon_em(1)`` and ``epsilon_em(2)``, respectively (default=vacuum).

.. _media_id_pml(3:2):

media_id_pml(3:2)
^^^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'``.
   | Media ID used in PML. The first index(1-3 rows) corresponds to *x*\ , *y*\ , and *z* axes. The second index(1-2 columns) corresponds to bottom and top of the axes.

.. _media_id_source1:

media_id_source1
^^^^^^^^^^^^^^^^

.. _media_id_source2:

media_id_source2
^^^^^^^^^^^^^^^^

integer, default=0
   | Available for ``theory='maxwell'``.
   | Media ID used in incident current source1/source2 to generate the first/second pulse.

.. _bloch_k_em:

bloch_k_em(3)
^^^^^^^^^^^^^

[Trial] real(8), default=0d0

   | Available for ``theory='maxwell'`` with ``yn_periodic='y'``.
   | Wavenumber used in Bloch boundary conditions. When sum(|bloch_k_em(:)|)>0, Bloch boundary conditions are automatically applied.

.. _bloch_k_em:

bloch_real_imag_em(3)
^^^^^^^^^^^^^^^^^^^^^

[Trial] character, default='real'

   | Available for ``theory='maxwell'`` with ``yn_periodic='y'`` and sum(|bloch_k_em(:)|)>0.
   | Specify real or imaginary parts for exp(ikr) used in Bloch boundary conditions.
   | Options:
   |   ``'real'``
   |   ``'imag'``

.. _ase_num_em:

ase_num_em
^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'`` with ``yn_periodic='n'``.
   | Number of energy or wavelength grid points specified by ``ase_ene_min_em/ase_ene_max_em`` or ``ase_wav_min_em/ase_wav_max_em``.
   | If this is specified as larger than 0, Absorption-, Scattering-, and Extinction-cross-sections will be outputed at the end of calculation.
   | Those are normalized by the spectral distribution of the incident pulse.

.. _ase_ene_min_em:

ase_ene_min_em
^^^^^^^^^^^^^^
.. _ase_ene_max_em:

ase_ene_max_em
^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``ase_num_em>0`` and ``yn_periodic='n'``.
   | Energy range for Absorption-, Scattering-, and Extinction-cross-sections.

.. _ase_wav_min_em:

ase_wav_min_em
^^^^^^^^^^^^^^
.. _ase_wav_max_em:

ase_wav_max_em
^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``ase_num_em>0`` and ``yn_periodic='n'``.
   | Wavelength range for Absorption-, Scattering-, and Extinction-cross-sections.

.. _ase_smedia_id_em:

ase_smedia_id_em
^^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'`` with ``ase_num_em>0`` and ``yn_periodic='n'``.
   | Media ID used as surrounding media.

.. _ase_box_cent_em(3):

ase_box_cent_em(3)
^^^^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'`` with ``ase_num_em>0`` and ``yn_periodic='n'``.
   | ``ase_box_cent_em(1:3)=x,y,z`` spesifies location of the center of a closed surface (box shape) to calculate Absorption-, Scattering-, and Extinction-cross-sections.

.. _ase_box_size_em(3):

ase_box_size_em(3)
^^^^^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``ase_num_em>0`` and ``yn_periodic='n'``.
   | ``ase_box_size_em(1:3)=X,Y,Z`` spesifies size of a closed surface (box shape) to calculate Absorption-, Scattering-, and Extinction-cross-sections.

.. _art_num_em:

art_num_em
^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'`` with ``yn_periodic='y'``.
   | Number of energy or wavelength grid points specified by ``art_ene_min_em/art_ene_max_em`` or ``art_wav_min_em/art_wav_max_em``.
   | If this is specified as larger than 0, Absorption-, Reflection-, and Transmission-ratas will be outputed at the end of calculation.
   | Those are normalized by the spectral distribution of the incident pulse.

.. _art_ene_min_em:

art_ene_min_em
^^^^^^^^^^^^^^
.. _art_ene_max_em:

art_ene_max_em
^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``art_num_em>0`` and ``yn_periodic='y'``.
   | Energy range for Absorption-, Reflection-, and Transmission-ratas.

.. _art_wav_min_em:

art_wav_min_em
^^^^^^^^^^^^^^
.. _art_wav_max_em:

art_wav_max_em
^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``theory='maxwell'`` with ``art_num_em>0`` and ``yn_periodic='y'``.
   | Wavelength range for Absorption-, Reflection-, and Transmission-ratas.

.. _art_smedia_id_em:

art_smedia_id_em
^^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``theory='maxwell'`` with ``art_num_em>0`` and ``yn_periodic='y'``.
   | Media ID used as surrounding media.
   
.. _art_plane_bot_em(3):

art_plane_bot_em(3)
^^^^^^^^^^^^^^^^^^
.. _art_plane_top_em(3):

art_plane_top_em(3)
^^^^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``theory='maxwell'`` with ``art_num_em>0`` and ``yn_periodic='y'``.
   | ``art_plane_bot_em(1:3)=x1,y1,z1`` and ``art_plane_top_em(1:3)=x2,y2,z2`` spesify location of bottom and top planes on the propagation axis to calculate Absorption-, Reflection-, and Transmission-ratas.

.. _yn_make_shape:

yn_make_shape
^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='maxwell'``.
   | Switch for making shape. This is same functionality for ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _yn_output_shape:

yn_output_shape
^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='maxwell'``.
   | Switch for outputing shape file in cube format when ``yn_make_shape='y'``.
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _yn_copy_x:

yn_copy_x
^^^^^^^^^
.. _yn_copy_y:

yn_copy_y
^^^^^^^^^
.. _yn_copy_z:

yn_copy_z
^^^^^^^^^
character, default='n'

   | Available for ``theory='maxwell'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).
   | Options:
   |   ``'y'``
   |   ``'n'``

.. _rot_type:

rot_type
^^^^^^^^
character, default='radian'

   | Available for ``theory='maxwell'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).
   | Options:
   |   ``'radian'``
   |   ``'degree'``

.. _n_s:

n_s
^^^
integer, default=0

   | Available for ``theory='maxwell'``  and ``theory='maxwell_sbe'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _typ_s(:):

typ_s(:)
^^^^^^^^
character, default='none'

   | Available for ``theory='maxwell'``  and ``theory='maxwell_sbe'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _id_s(:):

id_s(:)
^^^^^^^
integer, default=0

   | Available for ``theory='maxwell'`` and ``theory='maxwell_sbe'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _inf_s(:,10):

inf_s(:,10)
^^^^^^^^^^^
real(8), default=0

   | Available for ``theory='maxwell'`` and ``theory='maxwell_sbe'``.
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _ori_s(:,3):

ori_s(:,3)
^^^^^^^^^^
.. _rot_s(:,3):

rot_s(:,3)
^^^^^^^^^^
real(8), default=0d0

   | Available for ``theory='maxwell'``
   | See ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html).

.. _&analysis:

&analysis
---------

.. _projection_option:

projection_option
^^^^^^^^^^^^^^^^^

character, default='no'

   | Available for TDDFT based options of ``theory``.
   | Methods of projection to analyze the excited states (e.g. the number of excited electrons).
   | Output files: SYSname_nex.data, SYSname_ovlp.data
   | Options:
   |   ``'no'`` / no projection.
   |   ``'gs'`` / projection to eigenstates of the ground-state Hamiltonian whose k-point is shifted as k+A(t)/c (i.e. Houston functions).
   |   ``'td'`` / projection to instantaneous eigenstates of the time-dependent Hamiltonian.

.. _out_projection_step:

out_projection_step
^^^^^^^^^^^^^^^^^^^

integer, default=100

   | Available when ``projection_option`` is specified.
   | Resuts of the projection analysis will be outputted every ``out_projection_step`` steps during the time-propagation.

.. _threshold_projection:

threshold_projection
^^^^^^^^^^^^^^^^^^^^

real(8), default=1e-6

   | Available when ``projection_option`` is specified.
   | Convergence threshold for the iteration of the eigenstates calculation.z

.. _yn_out_intraband_current:

yn_out_intraband_current
^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available when ``projection_option`` is specified.
   | Switch for output of the intra-band current density [T. Otobe, Phys. Rev. B 94, 235152 (2016).].
   | Output file: SYSname_intra_current.data
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _nenergy:

nenergy
^^^^^^^

integer, default=1000

   | Number of energy grid points for frequency-domain analysis. This parameter is used, for examples, in ``theory='tddft_response'`` and ``theory='maxwell'``.

.. _de:

de
^^

real(8), Default=0.01d0 (eV)

   | Energy grid size for frequency-domain analysis.
   | This parameter is used, for examples, in ``theory='tddft_response'`` and ``theory='maxwell'``.

.. _out_rt_energy_step:

out_rt_energy_step
^^^^^^^^^^^^^^^^^^

integer, default=10

   | Available for the TDDFT based option of ``theory``.
   | Total energy is calculated and printed every ``out_rt_energy_step`` time steps.

.. _yn_out_rt_energy_components:

yn_out_rt_energy_components
^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for the TDDFT based option of ``theory``.
   | Switch for printing out the energy components such as the kinetic energy term. The total energy is the sum of the energy components.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_psi:

yn_out_psi
^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch for output of orbitals.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   | The format of the output is specified by &analysis/``format_voxel_data``.

.. _yn_out_dos:

yn_out_dos
^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch for output of density of states.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_pdos:

yn_out_pdos
^^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch for output of projected density of states.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_dos_set_fe_origin:

yn_out_dos_set_fe_origin
^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available when ``yn_out_dos='y'`` or ``yn_out_pdos='y'``.
   | Switch to set the Fermi energy to zero in the energy axis of DoS.
   | If the temperature is not specified, this option sets the valence band maximum to zero.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_dos_start:

out_dos_start
^^^^^^^^^^^^^

real(8), default=-1d10 (eV)

.. _out_dos_end:

out_dos_end
^^^^^^^^^^^

real(8), default=1d10 (eV)

   | Available when ``yn_out_dos='y'`` or ``yn_out_pdos='y'``.
   | Lower/Upper bound of the energy range for the density of states spectra.
   | If this value is lower/higher than a specific value near the lowest/highest energy level, this parameter is re-set to the value.

.. _out_dos_nenergy:

out_dos_nenergy
^^^^^^^^^^^^^^^

integer, default=601

   | Available when ``yn_out_dos='y'`` or ``yn_out_pdos='y'``.
   | Number of energy points sampled in the density of states spectra.

.. _out_dos_function:

out_dos_function
^^^^^^^^^^^^^^^^

character, default='gaussian'

   | Available when ``yn_out_dos='y'`` or ``yn_out_pdos='y'``.
   | Choice of the smearing function for the density of states spectra.
   | Options:
   |   ``gaussian``  / Gaussian function
   |   ``lorentzian`` / Lorentzian function

.. _out_dos_width:

out_dos_width
^^^^^^^^^^^^^

real(8), default=0.1d0 [eV]

   | Available when ``yn_out_dos='y'`` or ``yn_out_pdos='y'``.
   | Smearing width used in the density of states spectra.

.. _yn_out_dns:

yn_out_dns
^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch to output electron density distribution of the ground state.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_dns_rt:

yn_out_dns_rt
^^^^^^^^^^^^^

character, default='n'

   | Available when ``theory='dft_md' or 'theory=tddft_pulse'``.
   | Switch to output electron density distribution during the time-propagation.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_dns_rt_step:

out_dns_rt_step
^^^^^^^^^^^^^^^^^^

integer, default=50

   | Available when ``theory='dft_md' or 'theory=tddft_pulse'``.
   | Density is outputted every ``out_dns_rt_step`` steps.

.. _yn_out_dns_ac_je:

yn_out_dns_ac_je
^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='single_scale_maxwell_tddft'``.
   | Switch to print the electron density, vector potential, electronic current, and ionic coordinates every ``out_dns_ac_je_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   | The data written in binary format are divided into files corresponding to the space-grid parallelization number.

.. _out_dns_ac_je_step:

out_dns_ac_je_step
^^^^^^^^^^^^^^^^^^

integer, default=50

   | Available for ``theory='single_scale_maxwell_tddft'``.
   | Electron density, vector potential, electronic current, and ionic coordinates are outputted every ``outdns_dns_ac_je_step`` time steps.

.. _yn_out_micro_je:

yn_out_micro_je
^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based methods.
   | Switch to print the microscopic electron current density (``je_micro_***`` files) at every ``out_micro_je_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_micro_je_step:

out_micro_je_step
^^^^^^^^^^^^^^^^^

integer, default=50

   | Available for TDDFT based methods with ``yn_out_micro_je='y'``.
   | See ``yn_out_micro_je``.


.. _yn_out_dns_trans:

yn_out_dns_trans
^^^^^^^^^^^^^^^^

[currently not available] character default='n'

   | Available for ``theory='tddft_pulse'``.
   | Switch to calculate transition density at specified frequency omega (specified by ``out_dns_trans_energy``), drho(r,omega)=FT(rho(r,t)-rho_gs(r))/T.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_dns_trans_energy:

out_dns_trans_energy
^^^^^^^^^^^^^^^^^^^^

[currently not available] real(8), default=1.55d0 [eV]

   | Available for ``theory='tddft_pulse'``.
   | A frequency to output drho(r,omega)=FT(rho(r,t)-rho_gs(r))/T.

.. _yn_out_elf:

yn_out_elf
^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft'``.
   | Switch to output the electron localization function.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_elf_rt:

yn_out_elf_rt
^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='dft_md', 'tddft_pulse'``.
   | Switch to output the electron localization function during the time propagation every ``out_elf_rt_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_elf_rt_step:

out_elf_rt_step
^^^^^^^^^^^^^^^

integer, default=50

   | Available for ``theory='dft_md', 'tddft_pulse'``.
   | Electron localization function during the time propagation is outputted every ``out_elf_rt_step`` time steps.

.. _yn_out_estatic_rt:

yn_out_estatic_rt
^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='tddft_pulse'``.
   | Switch to print the static electric field during the time propagation every ``out_estatic_rt_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_estatic_rt_step:

out_estatic_rt_step
^^^^^^^^^^^^^^^^^^^

integer, default=50

   | Available for ``theory='tddft_pulse'``.
   | The static electric field during the time propagation is outputed every ``out_estatic_rt_step`` time steps.

.. _yn_out_rvf_rt:

yn_out_rvf_rt
^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based options and 'dft_md' option of ``theory``.
   | Switch to print the coordinates[A], velocities[au], forces[au] of atoms during time-propagation in ``SYSname``\_trj.xyz every ``out_rvf_rt_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   | If ``yn_md='y'``, this option is automatically turned on.

.. _out_rvf_rt_step:

out_rvf_rt_step
^^^^^^^^^^^^^^^

integer, default=10

   | Available for TDDFT based options and 'dft_md' option of ``theory``.
   | The coordinates[A], velocities[au], forces[au] of atoms during time-propagation are outputed in ``SYSname``\_trj.xyz every ``out_rvf_rt_step`` time steps.

.. _yn_out_tm:

yn_out_tm
^^^^^^^^^

[Trial] character, default='n'

   | Available for ``yn_periodic='y'`` with ``theory='dft'``.
   | Switch to calculate and print the transition matrix elements between occupied and virtual orbitals to ``SYSname``\_tm.data after the ground state calculation.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_tm_bin:

yn_out_tm_bin
^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``yn_periodic='y'`` with ``theory='dft'``. Requires a build with MPI support.
   | Switch to calculate and print the transition matrix elements between occupied and virtual orbitals to ``data_for_restart/tm.bin`` (unformatted binary, written with MPI-IO) after the ground state calculation, in addition to (or instead of) the text output controlled by ``yn_out_tm``.
   | This binary file is one of the primitive-cell inputs read by a density-matrix unfolding calculation (``&unfolding/dm_unfold_option='primitive'``).
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_gs_sgm_eps:

yn_out_gs_sgm_eps
^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``theory='dft'``.
   | Switch to calculate and print conductivity (sigma) and dielectric function (epsilon) based on transition moment after convergence of the ground state calculation. These are printed in the output files, ``SYSname``\_sigma.data and ``SYSname``\_epsilon.data
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_gs_sgm_eps_mu_nu

out_gs_sgm_eps_mu_nu
^^^^^^^^^^^^^^^^^^^^

integer, default=3,3

   | Available for ``yn_out_gs_sgm_eps='y'`` with ``theory='dft'``.
   | Index of conductibity and dielectric tensol element calculated in this option. Default of (3,3) means zz element.

.. _out_gs_sgm_eps_width

out_gs_sgm_eps_width
^^^^^^^^^^^^^^^^^^^^

real(8), default=0.015d0 [eV]

   | Available for ``yn_out_gs_sgm_eps='y'`` with ``theory='dft'``.
   | Smearing width used in conductivity and dielectric function

.. _out_ms_step:

out_ms_step
^^^^^^^^^^^

integer, default=100

   | Available for ``theory='multi_scale_maxwell_tddft'``.
   | Some quantities are printed every ``out_ms_step`` time step in the Maxwell-TDDFT multiscale calculations.

.. _format_voxel_data:

format_voxel_data
^^^^^^^^^^^^^^^^^

character, default='cube'

   | Available for ``yn_out_psi='y'``, ``yn_out_dns(_rt)='y'``,  ``yn_out_dns_ac_je='y'``,  ``yn_out_elf(_rt)='y'``,  ``yn_out_estatic_rt='y'``.
   | Option of the file format for three-dimensional volumetric data.
   |   ``'avs'`` /  AVS format
   |   ``'cube'`` / cube format
   |   ``'vtk'`` / vtk format

.. _nsplit_voxel_data:

nsplit_voxel_data
^^^^^^^^^^^^^^^^^

integer, default=1

   | Available for ``format_voxel_data='avs'``.
   | Number of separated files for three dimensional data.

.. _yn_lr_w0_correction:

yn_lr_w0_correction
^^^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``yn_periodic='y'`` and ``trans_longi='tr'`` with ``theory='tddft_response'``.
   | Apply correction around zero frequency of dielectric function to suppress numerical error.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_current_decomposed:

yn_out_current_decomposed
^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based options of ``theory``.
   | Switch to output docomposed elements of the electron current density.
   | The sum of the docomposed elements is equal to the current density in SYSname_rt.data.
   | Output file: SYSname_current_decomposed.data
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_current_decomposed_step:

out_current_decomposed_step
^^^^^^^^^^^^^^^^^^^^^^^^^^^

integer, default=100

   | Available when ``yn_out_current_decomposed='y'``.
   | The decomposed current data is outputted every ``out_current_decomposed_step`` step.
   
.. _out_rt_spin_step:

out_rt_spin_step
^^^^^^^^^^^^^^^^

integer, default=100

   | Available for TDDFT based methods with ``spin='noncollinear'``.
   | The spin magnetization and spin current density are outputted every ``out_rt_spin_step`` time steps in the output file SYSname_rt_spin.data.
   | For the definition of the spin current, see [N. Tancogne-Dejean et al, npj Computational Materials 8, 145 (2022).].
   
.. _yn_out_mag_decomposed_rt:

yn_out_mag_decomposed_rt
^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based methods with ``spin='noncollinear'``.
   | Switch to output docomposed elements of the time-dependent spin magnetization at every ``out_rt_spin_step`` time steps.
   | Output file: SYSname_mag_decomposed_rt.data
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   
.. _yn_out_mag_micro_rt:

yn_out_mag_micro_rt
^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based methods with ``spin='noncollinear'``.
   | Switch to output voxel data files of the microscopic magnetization at every ``out_rt_spin_step`` time steps.
   | Output files: mag_micro_[xyz]_000001.<format_voxel_data> etc.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   
.. _yn_out_spin_current_decomposed:

yn_out_spin_current_decomposed
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based methods with ``spin='noncollinear'``.
   | Switch to output docomposed elements of the spin current density at every ``out_rt_spin_step`` time steps.
   | Output file: SYSname_spin_current_decomposed.data
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable
   
.. _yn_out_spin_current_micro:

yn_out_spin_current_micro
^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for TDDFT based methods with ``spin='noncollinear'``.
   | Switch to output voxel data files of the microscopic spin-current density at every ``out_rt_spin_step`` time steps.
   | Output files: spin_curr_micro_[xyz]_[xyz]_000001.<format_voxel_data> etc.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_perflog:

yn_out_perflog
^^^^^^^^^^^^^^

character, default='y'

   | Available for all ``theory``
   | Switch to print the performance log of routines and modules.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _format_perflog:

format_perflog
^^^^^^^^^^^^^^

character, default='stdout'

   | Available for ``yn_out_perflog = 'y'``
   | The output format of performance log.
   | Options:
   |   ``'stdout'`` / standard output unit
   |   ``'text'`` / save as a text file
   |   ``'csv'`` / save as a csv format file

.. _&poisson:

&poisson
--------

.. _method_poisson:

method_poisson
^^^^^^^^^^^^^^^^

character, Default='cg'

   | Available for ``yn_periodic='n'`` in DFT and TDDFT based options of ``theory``.
   | This papameter specify how to solve the Poisson equation.
   | Options:
   |  ``cg``/ Conjugate-Gradient(CG) method
   |  ``ft``/ Fourier transformation method
   |  ``dirichlet``/ Dirichlet boundary condition method

.. _layout_multipole:

layout_multipole
^^^^^^^^^^^^^^^^

character, Default=3

   | Available for ``yn_periodic='n'`` in DFT and TDDFT based options of ``theory``.
   | This papameter specify how to achieve multipole expansioin in the Hartree potential calculation.
   | Options:
   |  ``1``/ A single pole at the center.
   |  ``2``/ Multipoles are set at each center of atoms.
   |  ``3``/ Multipoles are set at the center of mass of electrons in prepared cuboids in each process.

.. _num_multipole_xyz(3):

num_multipole_xyz(3)
^^^^^^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``yn_periodic='n'`` in DFT and TDDFT based options of ``theory``.
   | Number of multipoles. When default is set, the number of multipoles is calculated automatically.

.. _lmax_multipole:

lmax_multipole
^^^^^^^^^^^^^^

[Trial] integer, default=4

   | Available for ``yn_periodic='n'`` in DFT and TDDFT based options of ``theory``.
   | A maximum order of the multipole expansion to prepare boundary condition of Poisson equation.

.. _threshold_cg:

threshold_cg
^^^^^^^^^^^^

real(8), default=1d-15 [a.u.]

   | Available for ``yn_periodic='n'`` in DFT and TDDFT based options of ``theory``.
   | A threshold for the convergence of the Hartree-cg calculation. A quantity examined is given by ||tVh(i)-tVh(i-1)||^2/(number of grids).

.. _&ewald:

&ewald
------

.. _newald:

newald
^^^^^^

integer, default=4

   | Available for ``yn_periodic='y'`` in DFT/TDDFT based options of ``theory``.
   | Parameter of the Ewald method for the ion-ion Coulombic interaction. Short-range part of the Ewald sum is calculated within ``newald``-th nearlist neighbor cells.

.. _aewald:

aewald
^^^^^^

real(8), default=0.5d0 [a.u.]

   | Available for ``yn_periodic='y'`` in DFT/TDDFT based options of ``theory``.
   | Square of range separation parameter for Ewald method (This parameter is given only in atomic unit).

.. _cutoff_r:

cutoff_r
^^^^^^^^

real(8), default=-1d0

   | Available for ``yn_periodic='y'`` in DFT/TDDFT based options of ``theory``.
   | Cut-off length in real-space. The length is automatically determined if ``cutoff_r`` < 0.

.. _cutoff_r_buff:

cutoff_r_buff
^^^^^^^^^^^^^

real(8), default=2d0 [a.u.]

   | Available for ``yn_periodic='y'`` in ``yn_md='y'`` or in ``theory='dft_md'``.
   | Buffer length in radius for book-keeping for real-space interaction.

.. _cutoff_g:

cutoff_g
^^^^^^^^

real(8), Default=-1d0

   | Available for ``yn_periodic='y'`` in DFT/TDDFT based options of ``thddeory``.
   | Cut-off in G-space in the Ewald method. No cut-off in default.

.. _&opt[Trial]:

&opt[Trial]
-----------

.. _nopt:

nopt
^^^^

integer, default=100

   | Available for ``yn_opt='y'`` in ``theory='dft'``.
   | The maximum step number of geometry optimization.

.. _convrg_opt_fmax:

convrg_opt_fmax
^^^^^^^^^^^^^^^

real(8), default=1d-3 (a.u.)

   | Available for ``yn_opt='y'`` in ``theory='dft'``.
   | Convergence threshold of geometry optimization is specified for the maximum force acting on atoms.

.. _max_step_len_adjust:

max_step_len_adjust
^^^^^^^^^^^^^^^^^^^

real(8), default=-1d0

   | Available for ``yn_opt='y'`` in ``theory='dft'``.
   | Set maximum optimization step length (if positive number is given)

.. _&md[Trial]:

&md[Trial]
-----------

.. _ensemble:

ensemble
^^^^^^^^

character, default='NVE'

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Ensemble in MD option:
   | Options:
   |  ``NVE``/ NVE ensemble (constant energy and volume system)
   |  ``NVT``/ NVT ensemble (constant temperature and volume system)

.. _thermostat:

thermostat
^^^^^^^^^^

character, default='nose-hoover'

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Thermostat in "NVT" option:
   | Options:
   |  ``nose-hoover``/ Nose-Hoover thermostat

.. _step_velocity_scaling:

step_velocity_scaling
^^^^^^^^^^^^^^^^^^^^^

integer, default=-1

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Time step interval for velocity-scaling. Velocity-scaling is applied if this is set to positive.

.. _step_update_ps:

step_update_ps
^^^^^^^^^^^^^^

integer, default=10

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Time step interval for updating pseudopotential (Larger number reduces computational time but increases inaccuracy).

.. _temperature0_ion_k:

temperature0_ion_k
^^^^^^^^^^^^^^^^^^

real(8), Default=298.15d0 [K]

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Setting ionic temperature in unit of [K] for NVT ensemble, velocity scaling and generating initial velocities.

.. _yn_set_ini_velocity:

yn_set_ini_velocity
^^^^^^^^^^^^^^^^^^^

character, Default='n'

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Switch to generate initial velocities.
   | Options:
   |  ``y``/ Generate initial velocity with Maxwell-Bortzman distribution
   |  ``n``/ disable

.. _file_ini_velocity:

file_ini_velocity
^^^^^^^^^^^^^^^^^

[Trial] character, default='none'

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | File name for reading initial velocities. This is read if the file name is given, then, the priority is higher than use of ``set_ini_velocity`` and restart data of velocities. The format is simply vx(iatom) vy(iatom) vz(iatom) in each line. The order of atoms must be the same as the given coordinates in the main input file. In case of using nose-hoover thermostat, a thermostat variable should be put at the last line (all atomic unit).

.. _thermostat_tau:

thermostat_tau
^^^^^^^^^^^^^^

real(8), default=1d0 [fs]
   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Parameter in Nose-Hoover method: controlling time constant for temperature.

..
   #XXX removed?#
   - **seed_ini_velocity** (integer, Default=123)
   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Random seed (integer number) to generate initial velocity if ``set_ini_velocity`` is set to y.
   Default is ``123``.
..

.. _yn_stop_system_mom:

yn_stop_system_mom
^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``yn_md='y'`` or ``theory='dft_md'``.
   | Center of mass is fixed every time step.
   | Options:
   |  ``y``/ enable
   |  ``n``/ disable

.. _&jellium:

&jellium
--------

.. _yn_jm:

yn_jm
^^^^^

character, default='n'

   | Available for the DFT/TDDFT based options of ``theory``.
   | Switch to use jellium model.
   | Options:
   |  ``y``/ enable
   |  ``n``/ disable
   | When ``yn_jm='y'``, ``&functional/xc`` must be ``'pz'``.

.. _yn_charge_neutral_jm:

yn_charge_neutral_jm
^^^^^^^^^^^^^^^^^^^^

character, default='y'

   | Available for ``yn_jm='y'`` in the DFT/TDDFT based options of ``theory``.
   | Option to enforce exact charge neutrality :
   | Options:
   |  ``y``/ enable. ``rs_bohr_jm`` is modified to fulfill exact charge neutrality.
   |  ``n``/ disable. ``rs_bohr_jm`` is not modified, and there may appears small charge-neutrality error.

.. _yn_output_dns_jm:

yn_output_dns_jm
^^^^^^^^^^^^^^^^

character, default='y'

   | Available for ``yn_jm='y'`` in the DFT/TDDFT based options of ``theory``.
   | Switch to output positive background charge density.
   | Options:
   |  ``y``/ enable
   |  ``n``/ disable

.. _shape_file_jm:

shape_file_jm
^^^^^^^^^^^^^

character, default='none'

   | Available for ``yn_jm='y'`` in the DFT/TDDFT based options of ``theory``.
   | Name of input shape file that contains positive background charge density to be used in the jellium model calculations. The shape file can be generated by using ``FDTD_make_shape`` in SALMON utilities (https://salmon-tddft.jp/utilities.html). When ``shape_file_jm='none'``, the shape of the positive background charge density is specified by ``sphere_nion_jm`` and ``sphere_loc_jm`` which generate spherical shapes.

.. _num_jm:

num_jm
^^^^^^

integer, Default=0

   | Available for ``yn_jm='y'`` in the DFT/TDDFT based options of ``theory``.
   | When ``shape_file_jm`` is not 'none', ``num_jm`` specifies number of media used in the jellium model. When ``shape_file_jm='none'``, ``num_jm`` specifies number of spherical shapes.

.. _rs_bohr_jm(:):

rs_bohr_jm(:)
^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``yn_jm='y'`` in the DFT/TDDFT based options of ``theory``.
   | When ``shape_file_jm`` is not 'none', ``rs_bohr_jm(n)`` spesifies the Wigner-Seitz radius of n-th media. When ``shape_file_jm='none'``, ``rs_bohr_jm(n)`` spesifies the Wigner-Seitz radius of n-th sphere.

.. _sphere_nelec_jm(:):

sphere_nion_jm(:)
^^^^^^^^^^^^^^^^^^

integer, default=0

   | Available for ``yn_jm='y'`` and ``shape_file_jm='none'`` in the DFT/TDDFT based options of ``theory``. ``sphere_nion_jm(n)`` spesifies ion number for n-th sphere. At present, only neutral systems can be treated.

.. _sphere_loc_jm(:,3):

sphere_loc_jm(:,3)
^^^^^^^^^^^^^^^^^^

real(8), default=0d0

   | Available for ``yn_jm='y'`` and ``shape_file_jm='none'`` in the DFT/TDDFT based options of ``theory``. ``sphere_loc_jm(n,1:3)=x,y,z`` spesifies location of center of mass for n-th sphere. Note that the coordinate system ranges from ``-al/2`` to ``al/2`` for ``&system/yn_periodic='n'`` while ranges from ``0`` to ``al`` for ``&system/yn_periodic='y'``.

.. _&code:

&code
-----

.. _yn_want_stencil_hand_vectorization:

yn_want_stencil_hand_vectorization
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='y'

   | Switch to use hand-vectorized optimization code of stencil in the hamiltonian calculation.
   | SALMON checks if the calculation can use the hand-vectorized code. If it fails, SALMON will use a typical implementation.

.. _yn_want_communication_overlapping:

yn_want_communication_overlapping
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Available for ``theory='tddft*' or '*maxwell_tddft'``
   | Switch to use computation/communication overlap algorithm to improve the performance of stencil in the hamiltonian calculation.
   | SALMON checks if the calculation can use the overlap algorithm. If it fails, SALMON will uses a non-overlap algorithm.

.. _stencil_openmp_mode:

stencil_openmp_mode
^^^^^^^^^^^^^^^^^^^

character, default='auto'

   | This option selects an OpenMP parallelization mode of stencil in the hamiltonian calculation.
   | Options:
   |   ``auto``    / SALMON decides the parallelization target automatically.
   |   ``orbital`` / OpenMP parallelization is applied to orbital (and k-point) loop.
   |   ``rgrid``   / OpenMP parallelization is applied to real-space grid loop.

.. _current_openmp_mode:

current_openmp_mode
^^^^^^^^^^^^^^^^^^^

character, default='auto'

   | This selects an OpenMP parallelization mode of the current calculation.
   | Options:
   |   ``auto``    / SALMON decides the parallelization target automatically.
   |   ``orbital`` / OpenMP parallelization is applied to orbital (and k-point) loop.
   |   ``rgrid``   / OpenMP parallelization is applied to real-space grid loop.

.. _force_openmp_mode:

force_openmp_mode
^^^^^^^^^^^^^^^^^

character, default='auto'

   | This selects an OpenMP parallelization mode of the force calculation.
   | Options:
   |   ``auto``    / SALMON decides the parallelization target automatically.
   |   ``orbital`` / OpenMP parallelization is applied to orbital (and k-point) loop.
   |   ``rgrid``   / OpenMP parallelization is applied to real-space grid loop.

.. _&sbe:

&sbe
-----

.. _num_sbe:

num_sbe
^^^^^^^^^^^^^^^^^

integer, default=1

   | Number of materials in the Maxwell-SBE calculations.

.. _sysname_sbe:

sysname_sbe(:)
^^^^^^^^^^^^^^^^^

character, default='default'

   | System name of each material in the Maxwell-SBE calculations. The index is the media ID whose maximum value is given by ``num_sbe``. 

.. _nk_sbe:

nk_sbe(:)
^^^^^^^^^^^^^^^^^

integer, default=-1

   | Total number of k-points in each material in the Maxwell-SBE calculations. The index is the media ID whose maximum value is given by ``num_sbe``. 

.. _nstate_sbe:

nstate_sbe(:)
^^^^^^^^^^^^^^^^^

integer, default=-1

   | orbitals/bands to be calculated in each material in the Maxwell-SBE calculations. The index is the media ID whose maximum value is given by ``num_sbe``. 

.. _nelec_sbe:

nelec_sbe(:)
^^^^^^^^^^^^^^^^^

integer, default=-1

   | Number of valence electrons in each material in the Maxwell-SBE calculations. The index is the media ID whose maximum value is given by ``num_sbe``. 

.. _al_sbe:

al_sbe(:,:)
^^^^^^^^^^^^^^^^^

real(8), default=0.d0

   | Spatial box size or lattice constants for cuboid cell (x, y, z) in each material in the Maxwell-SBE calculations. The first index(1-3 rows) corresponds to *x*\ , *y*\ , and *z* axes. The second index is the media ID whose maximum value is given by ``num_sbe``. 

.. _al_vec1_sbe:

al_vec_1_sbe(:,:)
^^^^^^^^^^^^^^^^^

.. _al_vec2_sbe:

al_vec_2_sbe(:,:)
^^^^^^^^^^^^^^^^^

.. _al_vec3_sbe:

al_vec_3_sbe(:,:)
^^^^^^^^^^^^^^^^^

integer, default=-1

   | Primitive lattice vectors for nonorthogonal cell in each material in the Maxwell-SBE calculations. The first index(1-3 rows) corresponds to *x*\ , *y*\ , and *z* components of the lattice vectors. The second index is the media ID whose maximum value is given by ``num_sbe``. 

.. _norder_correction:

norder_correction
^^^^^^^^^^^^^^^^^^^^^

integer, default=0

   | The order of the adiabatic correction to the electron current density in the Maxwell-SBE calculations.
   | Options:
   | ``0`` / no correction is applied
   | ``1`` / the correction terms up to the first order are included
   | ``>1`` / higher-order corrections are not supported in the present version

   | The adiabatic corrections compensate for the error of the velocity-gauge description of
   | electron dynamics that arises from the truncation of the number of bands;
   | cf. [V. S. Yakovlev and M. S. Wismer, *Comput. Phys. Commun.* 217, 82 (2017), https://doi.org/10.1016/j.cpc.2017.04.010].



.. _&dc:

&dc
---


.. _num_fragment(3):

num_fragment(3)
^^^^^^^^^^^^^^^

integer, default=0

   | Number of fragment decompositions in each direction.
   | The whole simulation cell is divided into
   | ``num_fragment(1) * num_fragment(2) * num_fragment(3)``
   | core regions. Each core region is then extended by the buffer specified by ``num_rgrid_buffer(1:3)`` to construct an overlapping fragment.
   | For DC-DFT, ``num_rgrid(i)`` must be divisible by ``num_fragment(i)``
   | in each direction. If ``num_fragment(i)>1``, that direction must have
   | ``num_kgrid(i)=1`` and ``dk_shift(i)=0``.
   | K-point sampling is allowed along directions with ``num_fragment(i)=1``.

.. _num_rgrid_buffer(3):

num_rgrid_buffer(3)
^^^^^^^^^^^^^^^^^^^

integer, default=0

   | Number of real-space grid points corresponding to the buffer thickness in each direction.
   | In DC-DFT, each core region is extended by a buffer region to form an overlapping fragment. 
   | If ``num_fragment(i)=1``, ``num_rgrid_buffer(i)`` must be ``0``.
   | In a split direction, the buffer thickness must not exceed the
   | core-region thickness, ``num_rgrid(i)/num_fragment(i)`` grid points.
   | Setting the buffer thickness equal to the core-region thickness is
   | generally recommended.

.. _nstate_frag:

nstate_frag
^^^^^^^^^^^

integer, default=0

   | Number of orbitals calculated in each fragment.
   | This parameter specifies the number of fragment Kohn-Sham orbitals retained in the local fragment calculation. 

.. _nproc_rgrid_tot(3):

nproc_rgrid_tot(3)
^^^^^^^^^^^^^^^^^^

integer, default=1

   | Number of MPI process decompositions in each direction for the real-space grid of the whole system.
   | The MPI process distribution in DC-DFT must be chosen consistently with
   | the fragment decomposition and the internal parallelization parameters
   | ``nproc_ob`` and ``nproc_rgrid(1:3)`` in the ``&parallel`` namelist.

.. _yn_dc_lcfo:

yn_dc_lcfo
^^^^^^^^^^

character, default='y'

   | Switch for the DC-LCFO calculation.
   | Options:
   | ``'y'`` / enable DC-LCFO
   | ``'n'`` / disable DC-LCFO

.. _yn_dc_lcfo_diag:

yn_dc_lcfo_diag
^^^^^^^^^^^^^^^

character, default='y'

   | Switch for diagonalizing the Hamiltonian matrix in the DC-LCFO calculation.
   | Options:
   | ``'y'`` / enable diagonalization of the Hamiltonian matrix
   | ``'n'`` / disable diagonalization; only the basis functions and Hamiltonian matrix will be stored

.. _lcfo_eigensolver:

lcfo_eigensolver
^^^^^^^^^^^^^^^^

character, default='eigenexa' when SALMON is built with EigenExa support; otherwise default='lapack'

   | Eigensolver used to diagonalize the Hamiltonian matrix in the DC-LCFO calculation.
   | Options:
   | ``'lapack'`` / use the LAPACK eigensolver
   | ``'eigenexa'`` / use the EigenExa eigensolver; SALMON must be built with EigenExa support
   | ``'chefsi'`` / use Chebyshev-filtered subspace iteration; SALMON must be built with ScaLAPACK support; cf. [S. Banerjee et al., *J. Chem. Phys.* 145, 154101 (2016), https://doi.org/10.1063/1.4964861].

   | For real-orbital DC-LCFO, ``'lapack'``, ``'eigenexa'``, and
   | ``'chefsi'`` are available subject to the required build options.
   | For complex-orbital DC-LCFO, diagonalization supports ``'lapack'``
   | and ``'chefsi'``; ``'eigenexa'`` is not supported.
   | Complex-orbital CheFSI requires ScaLAPACK support.
   | The eigensolver is not used when ``yn_dc_lcfo_diag='n'``.

   | CheFSI is an iterative eigensolver intended particularly for large-scale DC-LCFO calculations.
   | Its convergence and accuracy should be checked using the reported residuals.
   | For representative smaller systems, comparison with LAPACK or EigenExa is recommended.

.. _lcfo_diag_chefsi_filter_degree:

lcfo_diag_chefsi_filter_degree
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

integer, default=60

   | Polynomial degree of the Chebyshev filter used by the DC-LCFO CheFSI eigensolver.
   | A larger value applies a stronger filter but increases the cost of each iteration.
   | This parameter is used only when ``lcfo_eigensolver='chefsi'``.

.. _lcfo_diag_chefsi_filter_chunk_size:

lcfo_diag_chefsi_filter_chunk_size
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

integer, default=0

   | Number of vectors processed in each Chebyshev-filter chunk.
   | ``0`` selects the chunk size automatically based on the estimated workspace per MPI process.
   | A positive value specifies the chunk size explicitly.
   | A smaller value reduces memory consumption but increases the number of halo communications.
   | This parameter is used only when ``lcfo_eigensolver='chefsi'``.

.. _lcfo_diag_chefsi_max_cycle:

lcfo_diag_chefsi_max_cycle
^^^^^^^^^^^^^^^^^^^^^^^^^^^

integer, default=200

   | Maximum number of CheFSI filter cycles. Each cycle applies the Chebyshev filter,
   | orthonormalizes the active subspace, performs the Rayleigh--Ritz procedure, and evaluates the residuals.
   | The value must be a positive integer.
   | This parameter is used only when ``lcfo_eigensolver='chefsi'``.

.. _lcfo_diag_chefsi_residual_tolerance:

lcfo_diag_chefsi_residual_tolerance
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

real(8), default=1e-7

   | Convergence tolerance for the maximum normalized residual among the requested eigenpairs.
   | For eigenpair ``i``, the normalized residual is
   | ``||H x_i - lambda_i x_i|| / max(1 Ha, |lambda_i|)`` and is dimensionless.
   | The value must be greater than ``0`` and less than ``1``.
   | This tolerance is also used to determine whether converged eigenpairs can be locked.
   | This parameter is used only when ``lcfo_eigensolver='chefsi'``.

.. _lambda_cut:

lambda_cut
^^^^^^^^^^

real(8), default=1e-3

   | Truncation threshold for eigenvalues of the overlap matrix in the DC-LCFO basis construction.

.. _energy_cut:

energy_cut
^^^^^^^^^^

real(8), default=0

   | Energy cutoff for selecting fragment orbitals used in the DC-LCFO basis construction. The value must be given using the unit of energy as specified in ``&units/unit_system``.

.. _xi_dc:

xi_dc
^^^^^

real(8), default=-1.d0

   | Parameter for the density template potential in the DC-DFT calculation.
   | If ``xi_dc > 0``, the density template potential is enabled and ``xi_dc`` is used as the parameter of the potential.
   | If ``xi_dc <= 0``, the density template potential is disabled.

.. _file_atom_coor_frag:

file_atom_coor_frag
^^^^^^^^^^^^^^^^^^^

character, default='none'

   | Name of the file that contains atomic Cartesian coordinates for each fragment. The unit is specified by ``&units/unit_system``.
   | If a file with this name is placed in each fragment directory, such as
   | ``data_dcdft/fragments/000001/``, ``data_dcdft/fragments/000002/``,
   | ..., SALMON reads it as the atomic-coordinate file for the corresponding fragment.
   | This option enables calculations with modified fragment geometries, for example, by adding an artificial vacuum region to the buffer region.
   | The atomic coordinates in all fragment files must be constructed so as to be consistent with the atomic coordinates of the total system.

.. _yn_out_dc_fragment_coor:

yn_out_dc_fragment_coor
^^^^^^^^^^^^^^^^^^^^^^^

character, default='n'

   | Switch to output the Cartesian atomic coordinates used in each DC-DFT fragment.
   | If set to ``'y'``, SALMON writes the coordinates after applying the optional
   | ``file_atom_coor_frag`` override to
   | ``data_dcdft/fragments/XXXXXX/data_for_restart/atomic_coor.txt``,
   | where ``XXXXXX`` is the six-digit fragment index.
   | The coordinate unit follows ``&units/unit_system``.
   | The output file can be used to inspect the actual fragment geometry or as a
   | template for ``file_atom_coor_frag``.


.. _&unfolding:

&unfolding
----------

.. _dm_unfold_option:

dm_unfold_option
^^^^^^^^^^^^^^^^

character, default='no'

   | Available for ``yn_periodic='y'`` in the DFT/TDDFT based options of ``theory``. Requires a build with MPI support.
   | Selects the role of the calculation in a density-matrix unfolding workflow, which relates a fine-k-point ground-state calculation on a small (primitive) cell to a coarse-k-point calculation on a larger (super) cell built from it.
   | (Tentative) The current two-stage design (``'primitive'`` / ``'super'``) is planned to be extended to a three-stage primitive → reference → super scheme in the near future; the options and parameters described here may change accordingly.
   | Options:
   |   ``'no'``        / ordinary calculation; unfolding is not used.
   |   ``'primitive'`` / ground-state calculation on the primitive cell that prepares the data (wavefunctions, occupations, and, with ``yn_out_tm_bin='y'``, transition moments) later consumed by a ``'super'`` calculation. In this mode, ``&kgrid/num_kgrid`` specifies the fine k-point grid of the (virtual) supercell, and ``num_lkgrid`` specifies the coarser k-point grid that the corresponding ``'super'`` calculation will use; ``num_kgrid`` must be an integer multiple of ``num_lkgrid``, component-wise.
   |   ``'super'``     / real-time calculation on the actual supercell that reads the primitive-cell data prepared by a ``'primitive'`` run and unfolds its density matrix onto the primitive-cell Brillouin zone. In this mode, ``&kgrid/num_kgrid`` specifies the (coarse) k-point grid used by this calculation, and ``num_skgrid`` specifies the corresponding fine k-point grid of the primitive-cell run; ``num_skgrid`` must be an integer multiple of ``num_kgrid``, component-wise. This mode reads ``primitive/wfn.bin``, ``primitive/occupation.bin``, and ``primitive/tm.bin`` from a fixed relative path (not configurable via namelist), so the corresponding ``'primitive'`` run's ``data_for_restart`` output must be made available at (or linked to) a ``primitive`` subdirectory of the working directory before running.
   | The k-point sampling used by ``'primitive'`` and ``'super'`` always includes the Brillouin-zone boundary, with half weight along any direction whose relevant grid size is even, regardless of ``&kgrid/yn_gamma_centered`` (that switch affects only ``dm_unfold_option='no'``). Because of this, the actual number of k-points ``NK`` used internally can differ from the naive product of grid sizes; ``&parallel/nproc_k`` should be chosen to divide ``NK``, not the raw grid-size product.
   |   For ``'primitive'``: writing ``count(X) = X+1`` for even ``X`` and ``count(X) = X`` for odd ``X``, and ``num_hk(j) = num_kgrid(j)/num_lkgrid(j)``, ``NK = [count(num_lkgrid(1))*count(num_lkgrid(2))*count(num_lkgrid(3))] * [count(num_hk(1))*count(num_hk(2))*count(num_hk(3))]``. (Example: ``num_kgrid=2,2,2`` with ``num_lkgrid=1,1,1`` gives ``num_hk=2,2,2``, so ``NK=1*27=27``, not 8.)
   |   For ``'super'``: this calculation's own k-point count (the one relevant to its ``nproc_k``) is ``NK = count(num_kgrid(1))*count(num_kgrid(2))*count(num_kgrid(3))``, using this run's own ``&kgrid/num_kgrid``. ``num_skgrid`` only affects internal unfolding bookkeeping and does not change this run's own k-point count.

.. _num_lkgrid(3):

num_lkgrid(3)
^^^^^^^^^^^^^

integer, default=1,1,1

   | Available for ``dm_unfold_option='primitive'``.
   | Number of k-points for each direction of the coarser k-point grid that the corresponding ``dm_unfold_option='super'`` calculation will use. ``&kgrid/num_kgrid`` must be an integer multiple of ``num_lkgrid``, component-wise.

.. _num_skgrid(3):

num_skgrid(3)
^^^^^^^^^^^^^

integer, default=1,1,1

   | Available for ``dm_unfold_option='super'``.
   | Number of k-points for each direction of the finer k-point grid of the primitive-cell run whose density matrix is unfolded. Should be an integer multiple of ``&kgrid/num_kgrid``, component-wise.

.. _no_pr:

no_pr
^^^^^

integer, default=0

   | Available for ``dm_unfold_option='super'``.
   | Number of orbitals (bands) of the primitive cell, read from the ``'primitive'`` run's output, used to expand the supercell orbitals in terms of primitive-cell Bloch states. Because the supercell's occupied orbitals can project onto the primitive cell's formally unoccupied bands as well (band mixing from folding multiple primitive k-points into one supercell k-point), this must span the primitive-cell run's full computed band set, i.e. match ``&system/nstate`` of the ``'primitive'`` run, not just its number of occupied orbitals. A ``no_pr`` smaller than that truncates the expansion basis and silently gives an incomplete (too-small) unfolded density matrix; as a sanity check, the trace of the unfolded density matrix should come out close to the primitive cell's own electron count.

.. _out_dm_unfold_step:

out_dm_unfold_step
^^^^^^^^^^^^^^^^^^^

integer, default=100

   | Available for ``dm_unfold_option='super'`` with TDDFT based options of ``theory``.
   | The unfolded density-matrix quantities are calculated and written to ``SYSname``\_dm_unfold.data at the first and last time steps, and every ``out_dm_unfold_step`` time steps in between.

.. _yn_out_mom_distr_gs:

yn_out_mom_distr_gs
^^^^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``dm_unfold_option='super'``.
   | Switch to calculate and print the ground-state electron momentum distribution (obtained from the primitive-cell data) on a uniform grid of ``(2*nq_mom+1)**3`` points with spacing ``dq_mom``.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _yn_out_mom_distr_rt:

yn_out_mom_distr_rt
^^^^^^^^^^^^^^^^^^^^

[Trial] character, default='n'

   | Available for ``dm_unfold_option='super'`` with TDDFT based options of ``theory``.
   | Switch to calculate and print the electron momentum distribution during real-time propagation, on the same grid as ``yn_out_mom_distr_gs``, every ``out_mom_distr_rt_step`` time steps.
   | Options:
   |   ``'y'`` / enable
   |   ``'n'`` / disable

.. _out_mom_distr_rt_step:

out_mom_distr_rt_step
^^^^^^^^^^^^^^^^^^^^^^

integer, default=100

   | Available for ``yn_out_mom_distr_rt='y'``.
   | Time-step interval for writing the real-time electron momentum distribution.

.. _nq_mom:

nq_mom
^^^^^^

integer, default=0

   | Available for ``yn_out_mom_distr_gs='y'`` or ``yn_out_mom_distr_rt='y'``.
   | Half-width, in grid points, of the momentum-distribution output grid (``(2*nq_mom+1)**3`` points total). If set to 0 or a negative value, it is estimated automatically from ``&kgrid/num_kgrid``.

.. _dq_mom:

dq_mom
^^^^^^

real(8), default=0.0d0

   | Available for ``yn_out_mom_distr_gs='y'`` or ``yn_out_mom_distr_rt='y'``.
   | Grid spacing of the momentum-distribution output grid. If set to a value smaller than 1d-9, it is estimated automatically from the Brillouin-zone volume and ``&kgrid/num_kgrid``.


..
  #### Following keywords are commented out as these are originated from GCEED and supposed to be removed ####
  **Following variables are moved from the isolated part. Some of them may be added to common input, be combined to it, and be removed.**

  &group_fundamental[Trial]
  -------------------------

  - **iwrite_projection** (integer, Default=0)[Trial]
   | Available for ``theory='XXX'``.
   A variable for projection.

  - **itwproj** (integer, Default=-1)[Trial]
   | Available for ``theory='XXX'``.
   The projection is calculated every ``itwproj`` time steps.

  - **iwrite_projnum** (integer, Default=0)[Trial]
   | Available for ``theory='XXX'``.
   There is a malfunction in this variable.

  &group_others[Trial]
  ---------------------

  - **num_projection** (Interger, Default=1)[Trial]
   | Available for ``theory='XXX'``.
   |  of orbitals for projections.

  - **iwrite_projection_ob(200)** (Interger, Default=1, 2, 3, ..., 200)[Trial]
   | Available for ``theory='XXX'``.
   Orbital number to be written as projections.

  - **iwrite_projection_k(200)** (Interger, Default=1)[Trial]
   | Available for ``theory='XXX'``.
   This variable will be removed.


Native screened-exchange solver selection
-----------------------------------------

``hsex_w_solver`` (character, default ``'auto'``) belongs to ``&functional``.
``'auto'`` preserves the dense scalar and matrix-free SOC screening defaults.
``'dense'`` explicitly selects scalar dense reference screening.
``'reduced'`` selects the adopted opt-in, batched shared-response-space route
for scalar insulating equilibrium GS; see the internal-screening controls and
validated Si example above.
``'pdep'`` selects the Gamma-only low-rank screening route.
``'hybrid'`` keeps dense finite-q solves and uses the real-space action only
for the optical head/wings; it still constructs a dense H for finite q.
``'sternheimer'`` selects the real-space Hamiltonian-action solver for scalar
insulating GS preparation with ``yn_hsex_prepare_w='y'``. Integer occupations,
a common positive gap, converged occupied eigenpairs and an empty level
for the gap check are required. Fractional scalar pump updates continue to use the existing
path; this option does not yet accelerate them. SOC behavior is unchanged.

The additional ``HSEX_W_PHASE_SECONDS`` diagnostic reports rank-maximum
accumulated times for H construction, factorization, optical response, source
exchange, vertices, solves, reductions, dielectric assembly, redistribution,
Fourier transforms and reciprocity checks. Phase maxima may come from
different ranks and must not be added to infer the total wall time.
