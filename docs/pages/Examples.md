# Examples and Input Configuration

<!-- TODO: Describe test cases and example simulations for LEM. -->

LEM simulations are configured via `input/input.yaml` and executed from the `run/` directory:

```
./lem.x caseName
```

## Input Configuration (`input.yaml`)

The `input/input.yaml` file specifies domain and turbulence parameters, thermochemical stream states, initial conditions, and boundary conditions for each variable (`scal`, `ygas`, `enth`):

- **Domain and Turbulence Parameters**: `Ldomain`, `Li`, `k`, `nu`, `tRun`, `N_eta`, `C_lambda`, `dtFactor`, `dtWrite`, `unityLe`.
- **Thermochemistry (`thermo`)**: Cantera mechanism file (`mech`), pressure (`P`), oxidizer stream (`T0`, `X0`), and fuel stream (`T1`, `X1`).
- **Initial Conditions (`IC`)**: Mixture fraction profile (`mixf_profile`: `"tanh"`, `"linear"`, or `"block"`), transition width (`tanh_width`), and center locations (`xc1_mixf`, `xc2_mixf`).
- **Variable Boundary Conditions (`Vars`)**: Boundary condition types (`loType`, `hiType`: `D` for Dirichlet, `N` for Neumann, `P` for Periodic) and values (`lo`, `hi`) for `scal`, `ygas`, and `enth`.

<!-- TODO: Add detailed walkthroughs of specific benchmark cases (e.g., passive scalar mixing, non-premixed CH4/air combustion, unity vs. non-unity Lewis number). -->
