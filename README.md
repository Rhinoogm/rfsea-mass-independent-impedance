# Mass-Independent Impedance Control for RFSEA — minimal example

Companion example for:

> Kyeongmin Kim and Young Sam Lee, "Implementation of Mass-Independent
> Impedance Control for RFSEA Using a Linkage Arm," *IEEE Access*, vol. 7,
> pp. 104823–104832, 2019. DOI: [10.1109/ACCESS.2019.2932091](https://doi.org/10.1109/ACCESS.2019.2932091) (open access)

## Why this paper

In a powered lower-limb prosthesis, the load mass varies with the user.
An impedance controller tuned for one mass renders the wrong impedance
for another — for example, excessive knee flexion in early stance.
This paper implements an impedance controller for a reaction force
sensing elastic actuator (RFSEA) with a linkage arm that operates
independently of the varying load mass, by:

- estimating the load mass online with **recursive least squares (RLS)**,
- improving measurement accuracy with a **Kalman filter**, and
- improving force-control tracking with a **disturbance observer (DOB)**.

## What's in this repository

`simulate_mass_independent_impedance.py` is a small, self-contained
1-DOF simulation of the core idea. It is **not** a reproduction of the
paper's hardware or experimental parameters; the numbers are
illustrative. In the example, the load mass steps from 8 kg to 16 kg at
t = 2 s and an unknown 12 N disturbance appears at t = 3 s:

- a controller that keeps using the nominal 8 kg mass drifts away from
  the desired impedance response (RMS error ≈ 50 mm after the change),
- the RLS-adaptive controller re-estimates the mass (≈ 15.6 kg) and the
  disturbance (≈ 11.4 N) online and keeps tracking the desired
  impedance (RMS error ≈ 2.4 mm).

![Simulation result](mass_independent_impedance.png)

Run it with:

```bash
python3 simulate_mass_independent_impedance.py
```

Requires `numpy` and `matplotlib`.

## Citation

```bibtex
@article{kim2019mass,
  title={Implementation of Mass-Independent Impedance Control for RFSEA Using a Linkage Arm},
  author={Kim, Kyeongmin and Lee, Young Sam},
  journal={IEEE Access},
  volume={7},
  pages={104823--104832},
  year={2019},
  doi={10.1109/ACCESS.2019.2932091}
}
```

## Keywords

impedance control · series elastic actuator · RFSEA · prosthesis
control · robot control · recursive least squares · disturbance observer

## License

MIT. See [LICENSE](LICENSE). If you use this example, please cite the paper above; see [CITATION.cff](CITATION.cff).
