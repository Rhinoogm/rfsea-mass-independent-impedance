# Mass-Independent Impedance Control for RFSEA — prosthesis simulation

Companion simulation for:

> Kyeongmin Kim and Young Sam Lee, "Implementation of Mass-Independent
> Impedance Control for RFSEA Using a Linkage Arm," *IEEE Access*, vol. 7,
> pp. 104823–104832, 2019. DOI: [10.1109/ACCESS.2019.2932091](https://doi.org/10.1109/ACCESS.2019.2932091) (open access)

## What this is

A structural simulation of the powered lower-limb prosthesis controller,
following the firmware architecture (250 Hz loop):

- gait state machine (stance → pre-swing → swing flexion → swing
  extension → pre-landing) with per-state impedance (k, b, equilibrium)
  at 2.2 km/h,
- linkage kinematics and moment arm (L1 = 0.303 m, L2 = 0.099 m),
- disturbance observer, force P control + feedforward, current limit
  (5.06 A, 897 N), SEA spring (Ks = 194,489 N/m),
- RLS online estimation of inertia, damping, and load mass from the
  measured spring-force torque (swing phases), feeding gravity
  feedforward so the impedance response stays nearly unchanged as load
  mass varies.

It is **not** a reproduction of hardware experiment data. Parameters not
in the firmware (shank COM distance, base inertia, motor-drive velocity
response, external gait torque profile, sensor noise) are assumed and
marked `ASSUMED` in the code.

## Result

Peak swing flexion across load masses 2 / 4 / 6 kg:

| Controller | 2 kg | 4 kg | 6 kg | Spread |
|---|---|---|---|---|
| Fixed nominal 2 kg | 42.0° | 36.7° | 31.9° | 10.1° |
| RLS-adaptive | 42.1° | 43.6° | 43.8° | 1.7° |

Mass estimates converge to 2.00 / 3.97 / 5.91 kg.

Effective stiffness check (fixed gait state, ±1 Nm external torque,
2 kg load): stance 5.75 Nm/deg vs 5.0 set, pre-swing 1.14 vs 1.0 set —
the residual error comes from the force-tracking loop, not the
impedance law.

![Simulation result](prosthesis_impedance.png)

Run it with:

```bash
python3 simulate_prosthesis_impedance.py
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
