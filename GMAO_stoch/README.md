## Part 1: SPPT and SKEB

This code makes two kinds of random perturbation fields for the model:

| Scheme | Output | What it is |
|---|---|---|
| **SPPT** (Stochastically Perturbed Parameterization Tendencies) | `RNDPTR(IM,JM,LM)` | A random 2-D multiplier between −1 and 1, times a vertical taper |
| **SKEB** (Stochastic Kinetic Energy Backscatter) | `SKEBU_WT`, `SKEBV_WT` | Random 3-D wind perturbations |

You read it right: the random field is stored as **spherical-harmonic coefficients**. It evolves in time as an AR(1) process, and it is turned into grid values with a **Legendre transform followed by an FFT**.

### How the work flows

```
stochphysics.x (MKIAU_App)                  only caller in this repo
│
├─ setup_pattern            [stoch_module]   once; spectral work only on root
│  ├─ get_pert_grid         model grid → lat-lon grid, truncation T (=jcap), Gaussian grid
│  ├─ sub_init/sub_create   [initialize]     set sizes (nodes=1), allocate
│  ├─ sub_setup             [initialize]     precompute transform tables:
│  │   ├─ get_ls_node         which zonal wavenumbers each task owns
│  │   ├─ setlats_r           which latitudes each task owns   ← lats_nodes_r
│  │   ├─ glats               Gaussian latitudes and weights
│  │   ├─ epslon              recurrence coefficients ε
│  │   ├─ pln2eo_r            Legendre functions P̄ at each latitude
│  │   └─ gozrineo_r          P̄ × weight (and dP̄/dφ, never used)
│  ├─ init_sppt/init_skeb   read namelists from stoch.rc (or use defaults)
│  ├─ init_stochdata        initial random coefficients (SPPT: plus 100 spin-up steps)
│  └─ (cubed sphere) build lat-lon ESMF grid and bilinear lat-lon→cube regridder
│
├─ sppt_pattern  (each call)
│  └─ get_sppt → get_pattern_sppt
│       ├─ patterngenerator_advance      AR(1) step on the coefficients
│       ├─ scalarspect_to_grid           coefficients → Gaussian grid
│       │    ├─ sumfln_slg_gg              Legendre sum   (reads lats_nodes_r)
│       │    └─ four_to_grid               inverse FFT
│       └─ logit transform
│     gauss2grid → lat-lon;  × vfact_sppt(L);  scatter;  regrid to cubed sphere
│
└─ skeb_pattern  (each call)
   └─ get_skeb → get_pattern_skeb
        ├─ patterngenerator_advance_skeb   AR(1) step, every level
        ├─ 1-2-1 vertical smoothing filter
        ├─ streamfunction ψ → vorticity ζ
        └─ vrtdivspect_to_uvgrid           ζ → u,v (dezouv/dozeuv, sumfln_slg_gg, four_to_grid)
      gs2gd → lat-lon;  poleuv (fix pole rows);  scatter;  regrid to cubed sphere
```

If `STOCH_shutoff` ≠ 0, the patterns stop updating after `2*21600/DT` steps (12 hours).

### Grids chosen by `get_pert_grid`

| Model | Lat-lon grid (`im_ll × jm_ll`) | Truncation `jcap` | Gaussian grid (`lonr × latr`) |
|---|---|---|---|
| C12 | 48×25 | T15 | 48×24 |
| C24 | 96×49 | T31 | 96×48 |
| C48 | 144×91 | T62 | 192×94 |
| C90 | 288×181 | T126 | 384×190 |
| C180 | 576×361 | T254 | 768×384 |
| C360 | 1152×721 | T574 | 1760×880 |
| C720 | 2304×1441 | T878 | 2304×1152 |

### Key formulas

Notation: `l` in the code is the zonal wavenumber m, `n` is the total wavenumber, `a` = `rerth` is the Earth's radius, and η is unit Gaussian noise.

```
Pattern:   X(λ,φ) = Σ_{m=-T..T} Σ_{n=|m|..T}  c_n^m(t) · P̄_n^m(sin φ) · e^{imλ}

SPPT AR(1):   c(t+Δt) = φ·c(t) + σ·√(1-φ²)·S_n·η            φ = exp(-Δt/τ)
              S_n² ∝ exp(-n(n+1)·L²/(4a²)),  normalized so the grid-point variance is 1
              σ = sppt(i),  τ = sppt_tau(i),  L = sppt_lscale(i);  up to 5 patterns are summed
              then r = 2/(1+e^X) - 1        (= -tanh(X/2), so r is between -1 and 1)

SKEB AR(1):   c(t+Δt) = (1-α)·c(t) + √α·F0·(n+1)^p·σ·η       α = Δt/τ,  p = skeb_lscale (-1.27)
              F0 = √(4πa²·α·ΔE·Δt / Γ) / σ,   Γ = Σ n(2n+1)(n+1)^(2p+1),   ΔE = 1e-5 m²/s³
              ζ_n^m = -n(n+1)/a² · ψ_n^m · vfact_skeb(k)       (ζ = ∇²ψ)

Vertical taper (get_vfact), with s = (p_k + p_{k+1}) / (2·10⁵ Pa):
              vfact = 1                                        if s ≥ sigtop1
                    = (s - sigtop2)/(sigtop1 - sigtop2)        if sigtop2 < s < sigtop1
                    = 0                                        if s ≤ sigtop2
              (SPPT: the bottom two levels are reduced further when sppt_sfclimit is on)
```

### What the names mean

All of these come from GFS.

| Name | Meaning |
|---|---|
| `jcap` | Triangular truncation T |
| `l`, `n` | Zonal wavenumber m, total wavenumber n |
| `ev`/`e`, `od`/`o` | Coefficients with n−m **even** / **odd**. P̄_n^m(−μ) = (−1)^(n−m) P̄_n^m(μ), so only the northern half of the latitudes needs to be computed. |
| `_ls` | Spectral arrays split across tasks by `l` |
| `trie_ls`, `trio_ls` | Coefficient arrays `(index, 1=real/2=imag, level)` for **tri**angular truncation, **e**ven / **o**dd |
| `len_trie_ls` | Length of those arrays, (T+1)(T+2)/2 |
| `jbasev`, `jbasod` | Starting offset of wavenumber `l` in the even / odd array |
| `indlsev(n,l)` | `jbasev + (n-l)/2 + 1`, the position of coefficient (n,l) |
| Top row `n = T+1` | Extra row the recurrences need; its coefficients are forced to 0 |
| `_r` | The GFS "r" grid. In GFS this was the physics grid; the dynamics grid used `_a`. `pln2eo_a` and `colrad_a` are unused leftovers. |
| `nodes`, `node`, `me` | Number of MPI tasks, a 1-based task number, this task's 0-based rank |
| `ls_nodes(:,p)`, `max_ls_nodes(p)` | The `l` values owned by task p, and how many there are |
| `ls_node(:,1:3)` | This task's `l`, `jbasev`, `jbasod` |
| `ls_dim` | Largest number of `l` values on any task |
| `lat1s_r(l)` | First latitude (counting from the pole) where wavenumber `l` is used. It is 1 everywhere here. |
| `latr2` | `latr/2`, the latitudes in one hemisphere |
| `colrad_r` | Colatitude in radians |
| `wgt_r` | Gaussian weight |
| `rcs2_r` | 1/cos²φ ("**r**eciprocal **c**os **s**quared") |
| `wgtcs_r` | weight/cos²φ |
| `epse`, `epso`, `epsedn` | ε_n^m, and ε/n ("**d**ivided by **n**") |
| `plnev_r`, `plnod_r` | P̄_n^m(μ_j), even / odd |
| `plnew_r`, `plnow_r` | P̄ × Gaussian weight ("**w**"), for grid → spectral |
| `pddev_r` | dP̄/dφ-type terms (never used) |
| `snnp1ev` | n(n+1) ("**s** **n** **n** **p**lus **1**") |
| `for_gr_r_1`, `for_gr_r_2` | Fourier-coefficient buffer (`lonrx = lonr+2` holds real/imag pairs) and grid-value buffer |
| `sumfln` | "**sum** of **f** over **l,n**": Legendre sum (spectral → Fourier). `_slg_gg` probably means semi-Lagrangian GFS, Gaussian grid. |
| `four2fln` | Fourier → spectral |
| `dezouv`, `dozeuv` | **d**ivergence **e**ven + vorticity (**zo**) odd → **u,v** (and the opposite parity) |
| `apev`, `apod` | Even and odd partial Legendre sums |
| `fp`, `fm` | F_north + F_south and F_north − F_south |
| `works`/`workr`, `kpts`/`kptr` | Send / receive buffers and counts for the GFS MPI_Alltoallv. That call is commented out and replaced by `workr = works`. |
| `liope`, `icolor`, `nodesio` | GFS "is there a separate I/O task", this task's color (2 = I/O task), number of compute tasks. `liope` and `icolor` are never set in GMAO_stoch. |

---

## Part 2: `lats_nodes_r` and the routines around it

**Meaning:** `lats_nodes_r(p)` is the number of Gaussian **lat**itudes owned by MPI task (**node**) p on the **r** grid. The plural "nodes" means it is an array over all tasks.

| Related variable | Meaning |
|---|---|
| `global_lats_r(k)` | Global latitude numbers, listed task by task |
| `lats_node_r` | Number of latitudes on *this* task |
| `ipt_lats_node_r` | Where this task's latitudes start in `global_lats_r` |
| `lats_dim_r` | Largest `lats_nodes_r` over all tasks (an array size) |
| `lonsperlar(j)` | Number of **lon**gitudes **per la**titude j on the **r** grid |

### Formula in `setlats_r` (setlats.f)

```
Inputs:   N_j = lonsperlar(j),  j = 1..latr  (j = 1 is the northernmost)
          (opt = 2 forces a full grid: N_j = lonr for every j)
          P   = nodesio  (= nodes = 1 here)
          G   = Σ_j N_j                      (ngrptg = number of grid points, global)

Walk j = 1..latr, filling task p = 0, 1, 2, ... in order:
   keep latitude j on task p   if   P·(n_p + N_j) ≤ G + r_p        (ngrptl = n_p + N_j)
   otherwise start task p+1 with latitude j, and set
        r_{p+1} = r_p + (G − P·n_p)                               (irest)

   n_p = points already on task p,   r_0 = 0

Same rule written another way (C_j = N_1 + … + N_j):
   latitude j stays on task p while   C_j ≤ (p+1)·G/P

Results:
   lats_nodes_r(p+1) = number of latitudes given to task p
   global_lats_r     = [task 0's latitudes, task 1's latitudes, …]   (contiguous blocks, north → south)

When every N_j is the same (true here):
   lats_nodes_r(p+1) = ⌊(p+1)·latr/P⌋ − ⌊p·latr/P⌋
```

So each task gets about G/P grid points, and `irest` carries each task's shortfall over to the next one. I checked this simplified formula against the actual algorithm with a short script for many values of `latr` and P, and it matched every time.

**Values in this code (nodes = 1):** `lats_nodes_r = [latr]`, `global_lats_r = [1, 2, …, latr]`, `lats_node_r = latr`, `ipt_lats_node_r = 1`, `lats_dim_r = latr`. For C90, `latr = 190`.

### Callers above it

```
stochphysics → setup_pattern → sub_setup → setlats_r
```

In `sub_setup`:

```
lats_dim_r  = max_p lats_nodes_r(p)
lats_node_r = lats_nodes_r(1)          (GFS used lats_nodes_r(me+1))
```

`sub_setup` also builds the tables that use these latitudes:

```
glats:      μ_j = sin φ_j are the roots of P_latr(μ)      (found by stepping and refining, Bonnet recurrence in poly)
            w_j = 2(1−μ_j²) / (latr² · P_{latr−1}(μ_j)²)
            rcs2_j = 1/cos²φ_j

epslon:     ε_n^m = √((n²−m²)/(4n²−1))

pln2eo_r:   normalized so that ∫₋₁¹ P̄² dμ = 1
            P̄_0^0     = 1/√2
            P̄_m^m     = √((2m+1)/(2m)) · cosφ · P̄_{m−1}^{m−1}
            P̄_{m+1}^m = √(2m+3) · sinφ · P̄_m^m
            P̄_n^m     = (sinφ · P̄_{n−1}^m − ε_{n−1}^m · P̄_{n−2}^m) / ε_n^m
            (uses Fukushima's extended-exponent numbers to avoid underflow at large m)

gozrineo_r: plnew = P̄ · w_j

lat1s_r(l): first j ≤ latr/2 with l ≤ min(T, N_j/2)        → 1 for every l here
```

### Where `lats_nodes_r` is actually read

```
get_sppt → get_pattern_sppt → scalarspect_to_grid   ┐
get_skeb → get_pattern_skeb → vrtdivspect_to_uvgrid ┴→ sumfln_slg_gg (mod_four.F90)
```

`four2fln_gg` also reads it, but nothing calls that routine.

Formula in `sumfln_slg_gg`:

```
offset_p = Σ_{q<p} lats_nodes(q)                      (ilat_list)
for each task p, for jj = 1..lats_nodes(p):
    lat = global_lats(offset_p + jj)
    ĵ   = min(lat, latr+1−lat)                        (fold to the matching northern latitude; ipt_ls)
    if ĵ ≥ lat1s(m):
       E_m(ĵ) = Σ_{n=m, m+2, …}   c_n^m · P̄_n^m(μ_ĵ)      (dgemm → apev)
       O_m(ĵ) = Σ_{n=m+1, m+3, …} c_n^m · P̄_n^m(μ_ĵ)      (dgemm → apod)
       F_m(lat) = E_m + O_m   if lat ≤ latr/2  (north)
                = E_m − O_m   if lat > latr/2  (south)
Store:  four_gr(2m+1, k, j) = Re F_m,   four_gr(2m+2, k, j) = Im F_m
        for j = 1..lats_node_r, at latitude global_lats(ipt_lats_node_r − 1 + j)
```

Then `four_to_grid` (inverse FFT with FFTPACK `rfftb`) gives the grid values:

```
X(λ_i, φ_j) = Re F_0 + 2 Σ_{m=1..T} [Re F_m · cos(mλ_i) − Im F_m · sin(mλ_i)],    λ_i = 2π(i−1)/lonr
```

The reverse direction (`four2fln_gg`, never called) is `c_n^m = Σ_{ĵ≤latr/2} w_ĵ · P̄_n^m(μ_ĵ) · (F_N ± F_S)`, with `+` when n−m is even and `−` when it is odd. These are the `fp`/`fm` arrays, and `plnew` = P̄·w.

---


## Part 3: Spherical harmonics symbols related to mathematical physics

Question: 

Lat-lon grid (im_ll × jm_ll) \
Gaussian grid (lonr × latr) \
l in the code is the zonal wavenumber m, n is the total wavenumber, \
Truncation jcap T 

These are spherical harmonic angular momentum like symbols in mathematical physics, what are their relationships

---

Answer:

The confusing part is that this code uses the letters the **opposite way from physics**. Once you swap them, the rest maps directly onto the angular-momentum algebra you already know.

### 1. The letter swap

| Meaning | Physics (Y_ℓ^m) | GFS code (most files) | `patterngenerator.f90` |
|---|---|---|---|
| Degree (total wavenumber): eigenvalue of L², number of nodal lines | **ℓ** | **`n`** | `degree` |
| Order (zonal/azimuthal wavenumber): e^{imλ} | **m** | **`l`** ⚠️ | `order`, `m` |
| Largest degree kept (truncation) | ℓ_max | **`jcap`** (= T, as in "T126") | `ntrunc` |
| Polar angle θ (colatitude) | θ | `colrad` | |
| cos θ = sin(latitude) | cos θ | `sinlat`, μ | |
| Longitude | φ | λ | |

So **the code's `l` is your m, and the code's `n` is your ℓ.** Only `patterngenerator.f90` uses the usual names (`degree`, `order`).

In your language, each spectral coefficient is

```
code:     c(n, l)      × P̄_n^l(μ) · e^{i l λ}
physics:  c_ℓm         × Y_ℓ^m(θ, φ)        with ℓ = n,  m = l,  θ = colrad,  cos θ = μ
```

A few code quantities are familiar QM objects:

| Code | QM equivalent |
|---|---|
| `snnp1 = n(n+1)` | Eigenvalue ℓ(ℓ+1) of L². On a sphere of radius a, ∇²Y = −n(n+1)/a² · Y. That is why SKEB computes ζ = −n(n+1)/a² · ψ. |
| `epse/epso = ε_n^m = √((n²−m²)/(4n²−1))` | The matrix element ⟨ℓ−1, m \| cos θ \| ℓ, m⟩, with ℓ = n (dipole selection rule Δℓ = ±1, Δm = 0). The recurrence μ·P̄_n = ε_{n+1}P̄_{n+1} + ε_n·P̄_{n−1} is exactly cos θ acting on \|ℓ m⟩. |
| `plnev/plnod` (n−m even/odd) | Parity: Y_ℓ^m(π−θ) = (−1)^{ℓ−m} Y_ℓ^m(θ). That is why only half the latitudes are computed. |
| Normalization | ∫₋₁¹ P̄² dμ = 1, so Y = P̄·e^{imλ}/√(2π). There is no Condon–Shortley (−1)^m sign. |
| Only m ≥ 0 stored | The field is real, so c_{n,−m} = (c_{n,m})*. The `2` in `(len_trie_ls, 2)` holds the real and imaginary parts. |

**Physical meaning:** m = number of waves around a latitude circle. n − m = number of zero crossings from pole to pole. n alone sets the horizontal size: wavelength ≈ 2πa/n (for n = 126, about 320 km).

### 2. Three spaces and how they connect

```
 spectral space            Gaussian grid             lat-lon grid           cubed sphere
 c(n,m), 0≤m≤n≤T    ──→    lonr × latr        ──→    im_ll × jm_ll    ──→   C_N (the model)
                  exact transform:            interpolation:          ESMF bilinear
                  Legendre sum + FFT          gauss2grid / gs2gd      regridder (L2C)
 size set by jcap = T      size set by T              size set by C_N
```

#### (a) Spectral space: the truncation T = `jcap`

You keep every (n, m) with 0 ≤ m ≤ n ≤ T, a triangle. That's "triangular truncation", the "T" in T126.

```
 n (code n, physics ℓ)
 T+1  ·  ·  ·  ·  ·  ·     ← "top row", needed only by the recurrences, forced to 0
 T    ●  ●  ●  ●  ●  ●
 ...  ●  ●  ●  ●  ●
 2    ●  ●  ●
 1    ●  ●
 0    ●
      0  1  2 ...    T   → m (code l, physics m)

 number of (n, m≥0) pairs = (T+1)(T+2)/2   = len_trie_ls
```

T is the only real resolution setting. Everything else is chosen to match it.

#### (b) The Gaussian grid (`lonr × latr`): tied to T by math

This is the grid where spectral ↔ grid conversion is **exact**:

- **Longitudes:** `lonr` equally spaced points. An FFT of length `lonr` represents e^{imλ} exactly for m up to (lonr−1)/2.
- **Latitudes:** the `latr` **Gaussian latitudes** are the roots of the ordinary Legendre polynomial P_latr(μ), computed in `glats`. Gaussian quadrature with `latr` points integrates polynomials in μ of degree ≤ 2·latr−1 exactly. A product P̄_n^m·P̄_n'^m is a polynomial of degree n+n' ≤ 2T, so orthogonality holds exactly on the grid.

That gives two standard rules:

| Rule | Longitudes | Latitudes | Use |
|---|---|---|---|
| Linear grid | lonr ≥ 2T+1 | latr ≥ T+1 | Transforming one field exactly |
| Quadratic grid | lonr ≥ 3T+1 | latr ≥ (3T+1)/2 | Products such as u·v with no aliasing (standard for spectral models) |

The pairs in `get_pert_grid` are the classic NCEP quadratic grids:

| T | 3T+1 ≤ lonr? | (3T+1)/2 ≤ latr? |
|---|---|---|
| T15 | 46 ≤ 48 ✓ | 23 ≤ 24 ✓ |
| T31 | 94 ≤ 96 ✓ | 47 ≤ 48 ✓ |
| T62 | 187 ≤ 192 ✓ | 93.5 ≤ 94 ✓ |
| T126 | 379 ≤ 384 ✓ | 189.5 ≤ 190 ✓ |
| T254 | 763 ≤ 768 ✓ | 381.5 ≤ 384 ✓ |
| T574 | 1723 ≤ 1760 ✓ | 861.5 ≤ 880 ✓ |
| T878 | 2635 > 2304 ✗ | 1317.5 > 1152 ✗ (meets only the linear rule) |

So the Gaussian grid points are about 1.5× denser than the smallest wave. For example, T126 gives about 0.94° grid spacing, while its shortest half-wavelength is about 1.4°.

#### (c) The lat-lon grid (`im_ll × jm_ll`): tied to the cube size, not to T

This is a regular grid that includes the poles. It exists only so MAPL/ESMF can regrid the result to the cubed sphere. Spacing is Δλ = 360°/im_ll and Δφ = 180°/(jm_ll−1).

| Model | Cube spacing (90°/N) | Lat-lon grid | Δλ × Δφ | T |
|---|---|---|---|---|
| C12 | 7.5° | 48×25 | 7.5° × 7.5° | 15 |
| C24 | 3.75° | 96×49 | 3.75° × 3.75° | 31 |
| C48 | 1.875° | 144×91 | 2.5° × 2° | 62 |
| C90 | 1° | 288×181 | 1.25° × 1° | 126 |
| C180 | 0.5° | 576×361 | 0.625° × 0.5° | 254 |
| C360 | 0.25° | 1152×721 | 0.3125° × 0.25° | 574 |
| C720 | 0.125° | 2304×1441 | 0.156° × 0.125° | 878 |

From C48 up, these are the standard GEOS lat-lon grids (144×91, 288×181, …). No formula links them to T; they're chosen to roughly match the cube's grid spacing. The step from the Gaussian grid to the lat-lon grid is an interpolation, not an exact transform.


## Part 4:  Minor considerations for using T14 for C12 and T30 for C24 (not using T15 and T31)


### 1. How the coefficients are stored

Each parity has one long 1-D array: `trie_ls` for n−m even, `trio_ls` for n−m odd. Each zonal wavenumber m gets a block in it, and the block starts right after offset

```
jbasev(m) = ⌊ m·(T+2) / 2 ⌋          (initialize.F90, sub_setup:  ls_node(i,2) = (i-1)*(JCAP+2)/2)
```

Each block must hold every n with n−m even, from n = m up to **T+1**. That last "top row" is needed by the recurrences and set to zero.

```
slots m needs = ⌊(T+3−m)/2⌋
```

The problem is m = 0:

| | slots needed | slots available before m=1's block |
|---|---|---|
| T even (T = 2K) | K+1 | K+1 ✓ |
| T odd (T = 2K+1) | **K+2** | **K+1** ✗ one short |

So when T is odd, the m=0 top row (n = T+1) lands on the first slot of the m=1 block, which belongs to (n=1, m=1). For T15:

```
slot:   1    2    3    4    5    6     7     8   │  9     10    11 ...
m=0:   n=0  n=2  n=4  n=6  n=8  n=10  n=12  n=14 │ n=16  ← top row spills over
m=1:                                             │ n=1   n=3   n=5 ...
```

For T14, the m=0 block holds n = 0…14 in slots 1–8. Its top row (n=15) has odd parity, so it goes in the other array and nothing spills over. The m=0 block is the only one that overflows; every other block fits for any T.

### 2. What goes wrong at T15 and T31

The code first fills in the real values for each block, then sets the top rows to zero, and the m=0 Legendre sum reads all of its slots. So the shared slot gets corrupted:

```
T=15: shared slot 9   (T=31: shared slot 17)
   snnp1ev  = 0      (should be n(n+1) = 2)
   kenorm·a = 0      (should be √2)
   m=0 Legendre sum reads slots 1..9, which includes the (1,1) coefficient
   pln2eo_r, m=0, n=T+1 divides by epse(slot 9) = 0

T=14 and T=30: every value correct, no shared slot
```

What that does to each output:

| Path | Effect at T15/T31 |
|---|---|
| **SKEB** | `dezouv`/`dozeuv` divide by `snnp1ev` (mod_uvdz.F90, lines 472–474 and 732–734). For (1,1) that is 0/0 = NaN. The NaN goes into the m=0 and m=1 Fourier coefficients at every latitude, and the FFT then spreads it to every grid point. **The SKEB winds are NaN everywhere.** |
| **SPPT** | Doesn't crash, but the zonal mean is wrong. The m=0 sum also adds slot 9 × `plnev_r(9)` = Re c₁¹ · P̄₁¹(μ) = Re c₁¹ · (√3/2)·cos φ. That's a fake east-west band, largest at the equator, that changes over time along with c₁¹. |
| **Setup** (both) | `pln2eo_r` divides by zero once. In a normal build the bad value is overwritten right away, so no harm. In a debug build that traps floating-point errors (e.g. `-fpe0`), the run stops there. |

C48 and finer grids use even T (62, 126, 254, 574, 878), so they are not affected.