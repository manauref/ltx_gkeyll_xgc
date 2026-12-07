# Simulation log

Gkeyll simulations with 863 mg of freshly evaporated Li.

- li863mg_103955_03-base: First simulation with Li 863 mg parameters. No
  neutrals.
- li863mg_103955_03-slow_elc: Multirate integration, with a phase of slow elc.
- li863mg_103955_04-base: Switched to this other time stamp because that's what XGC was using.
- li863mg_103955_04-ref: Adjusted sources and bcs parameters. Matches experiment, though experiment is from _03.

After fixing geo (i.e. ixptfmm-nmc3):
- li863mg_103955_04-ref-2x-adapt_src-ixptfmmain-nmc3: same as li863mg_103955_04-ref
- li863mg_103955_04-ref-2x-adapt_src-non_ambi: 2x simulations with nonambipolar
  adaptive sources.
- li863mg_103955_04-ref-3x: first 3x attempt. Ran, produced turb, crashed.
- li863mg_103955_04-ref-3x-adapt_src: Ran longer, but still crashed.
- li863mg_103955_04-ref-3x-adapt_src-non_ambi: Each species adapts to itself. Still crashed.

Gkeyll simulations with passivated Li.

- lipass_103795_03-base: First simulation with passivated Li parameters. No
  neutrals.
