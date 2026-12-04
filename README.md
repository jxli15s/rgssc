# rgssc: spin shift currents in correlated rhombohedral graphene

MATLAB code for the Hartree–Fock and shift-current calculations of

> J. Li, P. Pai, C. Yoon, F. Xia and F. Zhang,
> *Spin Shift Currents in Correlated Rhombohedral Graphene* (2026).

The package solves the self-consistent Hartree–Fock problem of charge-neutral
rhombohedral *N*-layer graphene (default *N* = 5) in a two-band effective model
with dual-gate-screened Coulomb interactions. It then computes the
flavour-resolved (spin × valley) shift conductivity σ<sup>abc</sup>(ω) of the
resulting symmetry-broken states. These include the layer antiferromagnet (LAF),
the ferrimagnet (FIM) and the quantum valley Hall (QVH) state.

## Requirements

- MATLAB R2021a or newer. No toolboxes are needed.
- On R2023a or newer the Hartree–Fock solver uses `pageeig` for speed; older
  releases fall back to a loop over `eig`.

## Quick start

```matlab
cd path/to/repository          % the folder that contains +rgssc
addpath(pwd)

% Hartree-Fock ground state at U_ext = 10 meV (ferrimagnet), 201 x 201 mesh
res = rgssc.hartree_fock(U_ext=10, Seed="LAF", nk=201);

% spin-resolved shift conductivity, physical sign, in A*Angstrom/V^2
sc = rgssc.shift_conductivity(res, Eph=linspace(0, 0.05, 1000));

plot(1e3*sc.Eph, 100*squeeze(sc.up(2,2,2,:)), 1e3*sc.Eph, 100*squeeze(sc.dn(2,2,2,:)))
xlabel('$\hbar\omega$ (meV)', 'Interpreter', 'latex'), ylabel('\sigma_{y,yy} (mA nm/V^2)'), legend('spin up', 'spin down')
```

Run the tests (about 15 s) and the examples:

```matlab
cd tests, results = run_tests();  cd ..
run examples/example_bands.m          % non-interacting bands, a few seconds
run examples/example_three_phases.m   % LAF / FIM / QVH shift currents, ~1.5 min
```

## Repository layout

```
+rgssc/
  swm_parameters.m          hopping parameters (gamma_0 ... gamma_4, delta) for N = 2..6
  two_band_hamiltonian.m    two-band effective Hamiltonian h_tau(k) in the (A_1, B_N) basis
  interlayer_potential.m    displacement-field term g(k) (H_U = U_ext g(k) sigma_z)
  kmesh_c3.m                C3-symmetric skew k mesh around the valley centre
  coulomb_dual_gate.m       dual-gate-screened Coulomb interaction between the outer layers
  hartree_fock.m            self-consistent Hartree-Fock (8 x 8: spin x valley x sublattice)
  shift_conductivity.m      flavour-resolved shift conductivity of a Hartree-Fock solution
  +nlc/                     generic shift-current kernel for a 2D band structure on a mesh
    shift_current_kernel.m  Sipe-Shkrebtii shift conductivity (skew-mesh finite differences)
    diag_mesh.m, gauge_fix_parallel_transport.m, skewgrid_ops.m,
    hermitianize_rmn.m, calculate_ef.m, fermi_dirac.m, get_opt.m
examples/
  example_bands.m           bands of the two-band model for several U_ext
  example_three_phases.m    charge and spin shift currents of the LAF, FIM and QVH states
tests/
  run_tests.m               model symmetries, HF phases, symmetry rules, regression values
```

Every function has a help text; for example, `help rgssc.hartree_fock`.

## Model and method

**Two-band model.** For each spin and valley τ = ±1, with π = τk<sub>x</sub> + ik<sub>y</sub>:

```math
h_\tau(\mathbf{k}) = r_N^{-1}\left[H_\mathrm{ch} + H_\mathrm{s} + H_\mathrm{tr}\right] + U_\mathrm{ext}\, g(\mathbf{k})\,\sigma_z
```

- H<sub>ch</sub> is the chiral term ∝ π<sup>N</sup>.
- H<sub>s</sub> contains the γ<sub>4</sub> and δ terms.
- H<sub>tr</sub> is trigonal warping from γ<sub>2</sub> and γ<sub>3</sub>.
- r<sub>N</sub> = Σ<sub>n=0</sub><sup>N−1</sup>(v<sub>0</sub>p/γ<sub>1</sub>)<sup>2n</sup> is the normalization.
- U<sub>ext</sub> is the potential difference between the two outermost layers.

The exact expressions are in `two_band_hamiltonian.m` and
`interlayer_potential.m`. The default parameters are γ<sub>0</sub> = 3160,
γ<sub>1</sub> = 435, γ<sub>2</sub> = −18.5, γ<sub>3</sub> = −322,
γ<sub>4</sub> = −67.5 and δ = −0.147 meV.

**Relation to the Methods.** By default the code uses the form of the model
with which the paper's Hartree–Fock and shift-current results were computed:

- Trigonal warping is kept to first order in γ<sub>3</sub>.
- In g(**k**) the layer sum runs to n = N − 2. The omitted n = N − 1 term is about 0.2% of U<sub>ext</sub>/2 at the band edge.

The option `SecondOrderGamma3=true` (N = 5 only) adds the three
second-order γ<sub>3</sub> terms of Methods Eq. (6). It is accepted by
`two_band_hamiltonian`, `interlayer_potential` (together with the valley index
`Tau`) and `hartree_fock`. On a 201 × 201 mesh these terms shift the
σ<sub>y,yy</sub> resonances by less than 0.05 meV and change the peak heights
by 2–7%.

**Hartree–Fock.**

- Interaction:
  - Dual-gate-screened Coulomb interaction, with gates at ±d<sub>gate</sub> = ±36.9 nm and ε = 27.
  - Same-layer and different-layer potentials between layers 1 and N, which carry the A<sub>1</sub> and B<sub>N</sub> orbitals.
- Self-energy terms:
  - Fock term, evaluated as an FFT convolution on the mesh.
  - Hartree term, the q → 0 limit.
  - Valley-interchange term of strength α<sub>VI</sub> = 0.03.
- Iteration:
  - Linear density mixing (0.3), inverse temperature β = 58 meV<sup>−1</sup>, convergence threshold 3×10<sup>−8</sup>.
  - The self-energy is C<sub>3</sub>-symmetrized at every iteration.
- Seeds and phases:
  - Each solution starts from an order-parameter seed (`Seed="LAF"`, `"QVH"`, `"QAH"` or `"none"`).
  - For every U<sub>ext</sub>, the paper keeps the solution with the lowest total energy `res.Etot` among the seeds.

**Shift current.** The converged states have no spin or valley coherence, so
`shift_conductivity` splits the Hartree–Fock Hamiltonian into four 2 × 2
flavour blocks. For each block it evaluates

```math
\sigma^{abc}(\omega) = \frac{\pi e^3}{\hbar^2}\int\frac{d^2k}{(2\pi)^2}\sum_{n\neq m} f_{nm}\,
\mathrm{Im}\left[r^b_{mn}\, r^c_{nm;a}\right]\delta(\omega_{mn}-\omega)
```

- r<sup>c</sup><sub>nm;a</sub> is the generalized derivative.
- The δ function is replaced by a Lorentzian with half-width ħη = 0.1 meV.
- Derivatives are taken by finite differences on the skew C<sub>3</sub> mesh, in a parallel-transport gauge.

## Conventions

| Quantity | Convention |
| --- | --- |
| Basis of `res.H` (8 × 8) | spin (↑, ↓) ⊗ valley (K, K′) ⊗ sublattice (A<sub>1</sub>, B<sub>N</sub>); index = 4s + 2v + o + 1 |
| Axes | x = zigzag, y = armchair; tensor index 1 = x, 2 = y, `sigma(a,b,c,:)` for J<sup>a</sup> = σ<sup>abc</sup>E<sup>b</sup>E<sup>c</sup> |
| Momenta | `res.mesh.kx`, `ky` in units of 1/a (a = 2.46 Å); the kernel uses 1/Å |
| Energies | Hartree–Fock in meV, shift-current routines in eV |
| Conductivity | A·Å/V²; multiply by `sc.to_mA_nm` = 100 for mA·nm/V² |
| Sign | `rgssc.nlc.shift_current_kernel` uses the Sipe–Shkrebtii expression with charge +e. `rgssc.shift_conductivity` returns the physical response of electrons (−1 × kernel), which is what the paper plots. |
| Flavours | `sc.sigma(:,:,:,:,f)`, f = K↑, K↓, K′↑, K′↓; `sc.total`, `sc.up`, `sc.dn` are the charge and spin-resolved sums |

Absolute Hartree–Fock energies include a constant Hartree shift. The chemical
potential `res.mu` is about 1.6 eV for N = 5. Only energy differences such as
band gaps and ħω are physical.

## Reproducing the paper

The defaults of `hartree_fock` and `shift_conductivity` are the paper's
parameters. The only exceptions are the mesh size `nk` and the photon-energy
grid.

| Result | Settings |
| --- | --- |
| U<sub>ext</sub> scan, phase diagram and spectra (Fig. 2) | 2001 × 2001 mesh, U<sub>ext</sub> = 0–30 meV; seeds `"LAF"` and `"QVH"` at each U<sub>ext</sub>, keeping the lower `Etot` |
| Shift-current spectra and analysis (Fig. 3) | `nk = 2001`, `kmax = 0.15`, `eta = 1e-4` |

**Mesh size.**

- Large meshes need a large-memory machine. At `nk = 2001`, each nk × nk × 8 × 8 complex array takes about 4 GB.
- Symmetry relations that hold exactly in the continuum, such as σ<sub>y,xx</sub> = −σ<sub>y,yy</sub> or exact valley degeneracies, are reached only on dense meshes. On a 61 × 61 mesh, σ<sub>y,xx</sub>/σ<sub>y,yy</sub> ≈ −0.65; at nk = 501 it is −0.999.

Scanning U<sub>ext</sub>:

```matlab
U = 0:1:20;  Etot = nan(numel(U), 2);  seeds = ["LAF", "QVH"];
for i = 1:numel(U)
    for j = 1:2
        r = rgssc.hartree_fock(U_ext=U(i), Seed=seeds(j), nk=201, verbose=false);
        Etot(i, j) = r.Etot;
    end
end
```

## Example output

`examples/example_three_phases.m` with the default 201 × 201 mesh prints
σ<sub>y,yy</sub> peaks in mA·nm/V²:

| State | U<sub>ext</sub> (meV) | spin ↑ | spin ↓ |
| --- | --- | --- | --- |
| LAF | 0 | +153.8 at 22.32 meV | −153.8 at 22.32 meV |
| FIM | 10 | +122.1 at 29.73 meV | −213.7 at 13.16 meV |
| QVH | 15 | +216.5 at 16.57 meV | +216.5 at 16.57 meV |

The pure spin current in the LAF state, the spin-split resonances of the FIM
state and the spin-degenerate response of the QVH state follow from the
symmetries discussed in the paper. Denser meshes shift the resonances slightly
and sharpen them.

## Validation

- `tests/run_tests.m` checks the following:
  - Hermiticity and the time-reversal, mirror M<sub>x</sub> and C<sub>3</sub> symmetries of the model, with and without the second-order γ<sub>3</sub> terms.
  - Agreement of `SecondOrderGamma3=true` with Methods Eqs. (5)–(6), written out independently.
  - The LAF and QVH Hartree–Fock ground states.
  - The vanishing charge shift current of the LAF state and the spin degeneracy of the QVH state.
  - Regression values.
- On 61 × 61 meshes at U<sub>ext</sub> = 0, 10 and 15 meV, the package was compared with the original research code used for the paper. The Hamiltonians, eigenvalues, chemical potential, total energy, order parameters and shift conductivities agree to machine precision.

## Citation

If you use this code, please cite the paper above (see also `CITATION.cff`).

## License

MIT; see `LICENSE`.
