# Filter interfaces and validation

## Rules

- Shared entry points stay outside `+filter_tailoring`: `PropagateDyn` and `ManageMeasLatency`.
- Functions for one mission stay inside `+filter_tailoring`: `BuildArchitectureTemplate`, `BuildInputStructsTemplate`,
  `ComputeMeasPredAndObsJacobian`, `ComputeMeasResiduals` and `ComputeProcessNoiseCov`.
- The consumer writes `ComputeDynFcn` and `ComputeDynMatrix`. This library ships no defaults with these names, because they would hide
  the functions of the consumer. Its tests install temporary versions.
- There is no second template package (`filter_templates_impl`).
- Wrappers for old function names come only when a repository needs them.
- Adaptive functions, their buffers and their state stay outside the filter kernels. Wrappers call them. See
  [adaptivity_algorithms_modernization_plan.md](developments/adaptivity_algorithms_modernization_plan.md).
- SimulationGears owns the solar pressure force, its table and the bias. This library maps filter states and consider flags
  to its inputs (`BuildFilterSrpLutInputs`, `EvalFilterSRPLutWithBias`, `EvalJac_SRPLutWithBias`). `EvalJac_InertialPosVelDyn` selects between
  cannonball and table. The table values are run time data; the selection is constant. See the
  [main page](main_page.md).
- Names of dynamics functions start with `EvalRHS_` and `EvalJac_`. There are no aliases for old names.

## Validation

Existing tests: linear Gaussian update against the information form, transition matrix, mapped process noise and
exponentially correlated states (`testRuntimeReferenceScenarios`, `testEvalMappedProcessNoiseFOGM`,
`testComputeTrapzMappedProcessNoiseCov`, `testTimeUpIntegratedProcessNoise`), solar pressure table (`testSrpLutFilterModels`,
`testSrpLutFilterCodegen`, `testSrpRuntimeFilterCodegen`).

Results for the solar pressure table (October 2026): source and compiled code differ by at most 4.4e-16 over 48 queries and 24 orbit
cases, also after a change of the table values in the same compiled function. The check of the transition matrix over 60 s gives
a relative difference of 2.7e-7.

- [ ] Test an observation update with a simplified LiDAR and centroid measurement from SimulationGears.
- [ ] Add one complete simulated estimation case to this repository.
- [ ] Check the normalized innovations in simulated runs.
- [ ] Add seeded random tests of the adaptive functions.

## Next

- [ ] Finish the adaptive functions before a wrapper uses them.
- [ ] Clean up the general observation update and time update around `filter_tailoring`.
- [ ] Let the MSCKF repository use the functions of this library and of SimulationGears instead of copies.
