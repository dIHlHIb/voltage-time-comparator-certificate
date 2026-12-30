# Origin and licensing

The [MIT license](LICENSE) covers the comparator work. The [original MIT notice](device/LICENSE) applies to the following six unchanged files and any adaptations of that work. Retain that notice with copies. The public source is [dIHlHIb/sram-hold-charge-certificate, capacity/src](https://github.com/dIHlHIb/sram-hold-charge-certificate/tree/HEAD/capacity/src), copyright 2026 dIHlHIb. [pins.py](pins.py) specifies the exact SHA-256 of each source file.

| File here | Use |
|---|---|
| [device/card.cpp](device/card.cpp) | Extract selected decimal parameters and check their digest |
| [device/device.h](device/device.h) | Constants and compact model functions |
| [device/interval.h](device/interval.h) | Outward arithmetic and elementary functions |
| [device/clip.h](device/clip.h) | Intersection and exponential cutoffs |
| [device/jet.hpp](device/jet.hpp) | Interval values, center values and first derivatives |
| [device/law.hpp](device/law.hpp) | Normalized terminal charges and currents |

The independent numerical implementation in [scalar.hpp](scalar.hpp) derives its equations from that same model. The elementary checks in [replay.py](replay.py) build on the approach in the upstream [device replay](https://github.com/dIHlHIb/sram-hold-charge-certificate/blob/HEAD/capacity/src/replay.py). The two-node reduction, local bounds, programs for this circuit, case partition, proofs and generated Lean data are specific to this comparator.

The model follows the UC Berkeley BSIM group's BSIM4 formulation with fixed choices in the code. Parameter credit goes to the [Predictive Technology Model project](https://mec.umn.edu/ptm/) and W. Zhao and Y. Cao, *New generation of predictive technology model for sub-45nm early design exploration*, IEEE Transactions on Electron Devices 53(11), 2006. The external PTM card and the parameter file generated from it are excluded from this distribution and its license. No Berkeley simulator code is included.

AI systems produced the analysis, implementations, tests and text. No human has reviewed them.
