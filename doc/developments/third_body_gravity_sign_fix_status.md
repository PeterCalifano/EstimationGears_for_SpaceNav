# Third-body gravity sign

For `u = r_body - r_sc`, in inertial axes with the origin at the main body, the acceleration and its derivative are

```text
a       = mu*(u/|u|^3 - r_body/|r_body|^3)
da/dr   = mu*(3*u*u'/|u|^5 - I/|u|^3)
```

`EvalRHS_DynLEO` and `EvalJac_3rdBodyGrav` had the opposite sign, for the general bodies and for the Sun. The correction is committed on
`feature/upgrade-filter-smoother-interface`. `develop` and the releases v0.1.0 to v0.3.0 still have the error. The pinned
SimulationGears of the feature branch contains its own correction.

`testThirdBodyGravityConsistency` compares acceleration and derivative with independent formulas, on the axes and in general
directions, and with finite differences.

- [ ] Merge the correction to `develop` and publish a release. Name the affected versions in its notes.
- [ ] Update repositories that pin an affected version. Generate their C++ code again from MATLAB; do not edit it by hand.
