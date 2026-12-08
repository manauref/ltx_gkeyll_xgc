LTX 103955_04: 2x with two adaptive sources per species

Starting point:
  ../li863mg_103955_04-ref-ixptfmmain-nmc3/gk_ltx_iwl_2x2v_p1.c

Both radial boundaries now use absorbing species boundary conditions.
The conducting-sheath parallel boundaries, core field-line closure, analytic
initial conditions, equilibrium, anomalous diffusion (D=4 m^2/s), grids,
velocity maps/extents, collisions, and run duration are inherited.

Source indices are the same for electrons and ions:
  [0] Inner-radial replacement: adapts to the receiving species' particle
      AND kinetic-energy loss at upper x, with no extra prescribed power.
      Radial Gaussian: center psi_max, sigma_psi=0.2*Lx_core.
      Periodically wrapped z Gaussian: sigma_z=pi/10; electrons at +pi/2,
      ions at -pi/2. These signs were selected because this IWL mapping has
      physical Z<0 at z>0 and physical Z>0 at z<0. They assume electron
      grad-B drift toward Z<0 and ion grad-B drift toward Z>0.
      The envelope at z=0 and z=+/-pi is 3.73e-6 of its peak.
      Adaptation uses the measured total boundary flux, which also includes
      anomalous diffusion; it does not isolate grad-B drift.
  [1] Vessel replacement/heating: adapts to the receiving species' particle
      loss at lower x and both SOL sheath boundaries (100% compensation).
      Same radial Gaussian, uniform in z. Energy adaptation is disabled:
      the target is 90 kW per species, 180 kW total, for the whole torus.
      Lost wall energy is NOT added to this prescribed external power.

Both species follow their OWN losses, rather than using the ion loss for
both species. Both sources inject zero-mean-flow Maxwellians. Profiles are
normalized using physical volume. The 2x volume is per unit toroidal angle,
so input power is 90000/(2*pi) W per species; multiply integrated diagnostics
by 2*pi for whole-torus rates. Temperature follows T=2*P/(3*Ndot), with
1 eV <= Te_source <= 800 eV and 1 eV <= Ti_source <= 400 eV.
Sources start at zero particle rate until boundary losses have been measured.
The external-power source cannot deliver its target when particle rate is zero.

Build/run from this directory (GKYL_SHARE can select another installation):
  make gk_ltx_iwl_2x2v_p1
  ./gk_ltx_iwl_2x2v_p1 -s3
  mpirun -np 2 ./gk_ltx_iwl_2x2v_p1 -M -d2 -s3
For a full run omit -s3. A CUDA build additionally takes -g.
Restart this simulation's own output with -r N. No analytic-start option or
imported donor distributions are needed. Run different cases separately.

Diagnostics include source and boundary-flux M0M1M2 rates. Adaptive particle
and temperature files contain two components, ordered [inner, vessel].
The source integrated moments contain the SUM of the two projected sources;
adaptive-source diagnostics are controller targets, not measured moments.
For whole-torus particle/momentum/power use 2*pi times (M0, m*M1, m*M2/2).
Do not infer actual deposited power solely from the temperature targets.

Baseline-grid limitation (retained at the user's request):
A three-step CPU check and separate projection checks found both electron
source corrections reach their 100-iteration limit and fall back to density
correction. Whole-torus powers after those first steps were approximately:
  electron inner: target 7.018 MW; actual 6.203 MW (about 11.6% low);
  electron vessel: target 90 kW; actual 98.74 kW (about 9.7% high);
  ion inner: relative power discrepancy about 3.6e-5;
  ion vessel: 90 kW, within about 3e-9 relative error.
The correction's convergence/fallback decision is local to each MPI rank.
On the same three-step two-rank test, total electron source power was about
7.116 MW, versus 6.301 MW in serial. Thus the unresolved baseline-grid
projection also produces decomposition-sensitive power deposition; a
successful time-step smoke test does not establish power accuracy.

These are short-startup measurements, not steady-state predictions. The
extra inner-source power compensates boundary energy loss and is separate
from the requested 180 kW external heating. Temperature clipping can further
change realized power as losses evolve.

A TEST-ONLY electron refinement (32x32 velocity cells, vpar extent multiplied
by 1.5, mu extent multiplied by 4) made both electron corrections converge;
the vessel power then matched 90 kW to about 3e-9 relative error. This
refinement is NOT applied to this input: the baseline grid is preserved.

Validation: compiled against the local installed Gkeyll library; three CPU
steps and a two-rank MPI three-step run completed with no RK stage failures.
Full-duration stability,
convergence, GPU execution, and memory-sanitizer checks have not been run.
