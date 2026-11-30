# CA1: todo before hand-in (deadline tomorrow 12:00)

Status checked 2026-11-30, rechecked the same evening, against the CA1 brief, the Overleaf report (Derivations, FE Implementation, Discussion), `ca1.m`, `calculate_total_heat_flux.m` and the `src/` element functions.

Points: Derivations + discussion 0.5p · BasicFEM implementations 0.5p · FE implementation + analysis 1.0p.
**The 1.0p part is the one with the biggest gap right now.** Section 5.2 has no numbers and no reasonableness discussion yet.

---

## 0. Quick wins (rest of them)

Done ✅ (rechecked): error messages, plot-title typos, "thourgh", unused `neumann_dofs` / duplicate `cdofs`, unique figure labels.

- [ ] **Re-export the 4 figures.** The PNGs in `Plots/` (20:47–20:51) are older than the title fix in `ca1.m`, so they probably still say "Tringular" / "Distrubution". Re-upload them to Overleaf.
- [ ] **ca1.m:228:** "from the room into the wall" prints **−3.0**. That's correct with "negative = into Ω", but say so: state the convention once in the report (Q = ∫ q·n dΓ, outward n, negative = into Ω), **or** print the magnitude, "3.0 W/m from the room into the wall".
- [ ] Don't put `ca1.asv` (MATLAB autosave) or the `Plots/` folder in the zip unless you want them there.

---

## 1. Section 5.1: Derivations

### 1a. Boundary-condition table: improve the motivations
The brief asks you to **define and motivate** Γ2, Γ3, Γ4, Γ6, Γ7. (Γ1/Γ5 "Given" is fine, and T_room/T_out plus the units are fixed ✅.)

- [ ] **Γ2 (hole):** the new note *"Flux goes into the boundary Ω"* has the right idea, but the wording is off: Ω is the domain, not the boundary. Better: "n points out of Ω (into the hole); heat enters Ω, so q₂ < 0". Also mention in the table row that it's the full pipe's Q_h divided by its full perimeter 2πr.
  - Guided maths: the full pipe gives Q_h per metre over its whole perimeter, which leads to
    $$q_2 = -\frac{Q_h}{2\pi r}$$
    The domain contains half the perimeter, πr, so the heat entering Ω is q₂·πr = Q_h/2 = 100 W/m. Use this number in the energy balance (section 2).
- [ ] **Γ3, Γ4, Γ6:** motivate the Dirichlet condition as "assume the surface temperature equals the air temperature (no surface resistance)". Then refer to the Discussion, where you criticise exactly this.
- [ ] **Γ7:** "same properties as Γ1 & Γ5" is weak. The brief says *the insulation covers the full boundary*, so k_insulation ≈ 0 and q_n ≈ 0.

### 1b. Strong → weak form ✅ (correct)
- [ ] Optional: say that k is **piecewise constant** (tiles 1.0 / floor 2.0 / wall 0.1). That's why D is set per element in the code.

### 1c. FE form / constrained system ✅ (correct)
The c_i argument, c_i = 0 on Γ_D, the partitioned system and the reactions are all there now.
- [ ] Cosmetic: the `\\` directly after `\intertext{...}` creates empty lines. Remove them.

### 1d. Approximated heat flux: **the quad part needs fixing**
Triangle part ✅. Quad part ❌: *"Hence grad(N_i) will vary … and therefore the heat flux as well"* is **too strong**. The task says "*not necessarily* constant".

- [ ] Fix the intro intertext: "Fouriers" → "Fourier's", `q` → $\underline{q}$, $\underline{D}$ → $\underline{\underline{D}}$, "Jacobian and the gradient **are**".
- [ ] Triangle: "the heat flux … **is** constant". Replace the `\\\\` with a blank line or `\medskip`.
- [ ] Quad: write it as a **counterexample**:

**Guided maths (quad):**
1. Note that the ∂N/∂ξ entries contain the *other* coordinate, so ∂N/∂ξ depends on ξ. For a general (non-parallelogram) quad, J depends on ξ too.
2. "Not necessarily" means: q = −D Σ grad(N_i) a_i is a **sum**, and the variation can cancel. Example: all a_i equal gives T constant and q = 0.
3. So show one case where it does **not** cancel:
   - Take the reference square as the physical element: x = ξ, so J = I.
   - Choose nodal values with alternating signs: a = [+1, −1, +1, −1] (node order as on the formula sheet).
   - Compute T^h = Σ N_i a_i yourself. The constant and linear terms cancel. What remains?
   - Take grad T^h and evaluate it at two different points, e.g. ξ = (0, 0) and ξ = (1, 1).
4. Conclusion sentence: "Because of the ξ₁ξ₂ term, grad T^h, and therefore qʰ, generally varies within a bilinear element. It is only constant in special cases (e.g. T^h linear in x on a parallelogram element)."

---

## 2. Section 5.2: FE implementation & analysis (1.0p, most missing)

The code works. I ran both meshes:

| | Triangles | Quads |
|---|---|---|
| elements / dofs | 1714 / 926 | 849 / 918 |
| T range | −10 … 66.56 °C | −10 … 66.59 °C |
| Heat in through Γ2 (`sum(f_neumann)`) | 99.75 W/m | 99.75 W/m |
| Q_tilesurface (q·n method) | 92.63 | 90.28 |
| Q_wallsurface (q·n, + = out of Ω) | −2.98 | −3.01 |
| Q_outsurface (q·n) | 12.47 | 12.45 |
| Sum out (q·n) | 102.1 | 99.73 |

`src/` check: both heat elements, both flux functions and both Neumann functions pass a patch test. That means K is symmetric with zero row sums, a linear T gives the exact flux on distorted elements, aᵀKa equals the exact energy, and the Neumann totals equal q·L on the correct nodes. **No bugs found in the BasicFEM functions.**

### Todo for the report
- [ ] **Add a results table** for the total heat fluxes (a), (b), (c), for **both** meshes, with units W/m (per metre depth), and state the sign convention in one sentence.
- [ ] **Energy balance check** (this is your best "reasonableness" argument). Guided:
  $$Q_\text{in}=\frac{Q_h}{2}\;\overset{!}{=}\;Q_a+Q_c-Q_{b}$$
  with Q_b defined as the heat going **from the room into** the wall. Compare both meshes with 100 W/m.
  - Why is Q_in = 99.75 and not 100? The **half circle is approximated by straight facets**. The polygon's length is slightly shorter than πr, so slightly less heat is applied. That's a discretisation error of the geometry, and it gets smaller with a finer mesh. Worth one sentence.
  - Why do the triangles give 102.1 > 99.75? The q·n method uses the **element-constant flux of the boundary element**, which isn't exactly the flux *on* the boundary. The quads (bilinear) get closer. Optional cross-check: the reaction method, r = K a − f summed over each node set, closes the balance exactly. (Remember the shared corner node between Γ3 and Γ4.)
- [ ] **Discuss the temperature plots** in 3–5 sentences. Guided checklist:
  - T_max sits at the pipe (Γ2): that's where the heat enters. Reasonable.
  - T stays between −10 and T_max. With no source in Ω, a maximum principle applies: no extreme values inside Ω.
  - The wall has a large temperature drop (k = 0.1 is small), while the floor is nearly uniform (k = 2.0). The gradient scales like 1/k for the same flux.
  - Isotherms meet Γ1, Γ5 and Γ7 at right angles, since q_n = 0 means the gradient is parallel to the boundary.
  - Triangles and quads agree (66.56 vs 66.59 °C), which suggests the mesh is fine enough.
- [ ] **Discuss the flux plots** in 2–3 sentences: arrows point away from the pipe toward the room surface and toward the outside; the flux is tangential at the insulated boundaries; the largest |q| is near the pipe (~330 W/m², compare with |q₂| = 318); in the wall the flux is small.
- [ ] Thermal bridge (the CA's title!): the heat lost through Γ6 to the outside (~12.5 W/m) is the cost of the floor–wall connection. One sentence.

---

## 3. Section 5.3: Discussion ⚠️ one physics error

- [ ] ❌ *"The Dirichlet boundary conditions … overestimate the heat-flow through the boundaries."* This is **wrong for the total**. The heat input is a **Neumann** condition (Q_h fixed), and in steady state everything that goes in must come out, so the total heat flow is 100 W/m regardless of the surface BCs. What the Dirichlet assumption *does* change:
  1. the **split** between the room (Γ3, Γ4) and the outside (Γ6),
  2. the **temperature level**. With a surface resistance, the floor surface would be > 20 °C, so the whole field, and the pipe temperature, shifts upwards.
- [ ] ❌ *"The error is larger in the floor where k = 2.0"*: Γ3 borders the **tiles** (k = 1.0). The floor structure (2.0) lies below. Guided argument: compare the surface resistance 1/α with the conduction resistance t/k of the layer next to it.
  $$R_\text{surf}=\frac{1}{\alpha}\approx 0.1\text{–}0.13\ \tfrac{\text{m}^2\text{K}}{\text{W}},\qquad R_\text{wall}=\frac{w_2}{k_\text{wall}}=\frac{0.2}{0.1}=2\ \tfrac{\text{m}^2\text{K}}{\text{W}}$$
  - Wall: R_surf ≪ R_wall, so ignoring R_surf is a small error. The Dirichlet BC is OK there.
  - Floor: R_tiles = h₃/k_tiles = 0.05/1.0 = 0.05, which is the same order as R_surf, so the error is large. That supports your conclusion, just with the correct numbers.
- [ ] Robin BC paragraph ✅ (q_n = α(T − T∞) has the correct sign for an outward n). Optional: mention typical α values (indoor ~8 W/m²K, outdoor ~25 W/m²K), and that it would add a term to K (the α-term multiplies the unknown T) and a term to f.

---

## 4. Hand-in package

- [ ] Zip structure per the brief: `src/` (BasicFEM only, **no** CA-specific functions) and `assignment/` (ca1.m, calculate_total_heat_flux.m, the `.inp` mesh files).
  - `calculate_total_heat_flux.m` is CA-specific, so it belongs in `assignment/` ✅. It's already outside src.
  - ⚠️ `ca1.m:7` and `ca1.m:26–27` use paths relative to the repo root (`assignments/CA1/...`). The brief says "the scripts should work provided that src is on the path", so test the **unzipped** folder once from a clean MATLAB session.
- [ ] Comment headers: `ca1.m` has one. Give `calculate_total_heat_flux.m` a short help text: what Q is, the sign convention, and why the factor 2 appears (reference facet length, valid since q and n_w are constant along the facet).
- [ ] Report: answers to the theory questions ✅, results + reasonableness (section 2 above) ❌, discussion (fix section 3) ⚠️.

---

## Suggested order (≈ 3–4 h total)
1. Re-export the 4 figures (section 0) → 10 min
2. Results table + energy balance + plot discussion (section 2) → 1–1.5 h
3. Discussion fix (section 3) → 20 min
4. Quad counterexample (section 1d) → 30 min
5. BC motivations (section 1a) → 15 min
6. Zip + test-run the unzipped folder → 15 min
