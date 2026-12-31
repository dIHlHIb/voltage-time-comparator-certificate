# 227.9 mV guarantees more than 2 ps of separation

In this **two-node voltage-to-time comparator model**, for either polarity and **every input difference from 227.9 to 300 mV**, the higher input's drain crosses its detector threshold within **13.930 ps** of launch. The other drain stays above its own threshold through the next **2 ps**. This holds for every combination in the continuous ranges below.

**At 227.83 mV one legal combination fails.** If the higher input trips first, the other edge arrives within 1.99984 ps. An earlier trip on the lower input would also fail. A failure of separation need not reverse the order.

Thus **227.9 mV** is the smallest 0.1 mV grid setting guaranteeing the entire interval from that setting to 300 mV. On a 1 mV grid it is 228 mV. The infimum of sufficient real settings lies in **[227.83, 227.90] mV**. The certificate leaves 0.07 mV unresolved and makes no monotonicity assumption.

**AI-produced, with no human review.** Lean checks the gate and load cover, integer budgets and implications conditional on strip evidence. For the adverse record, that premise already requires the deadline and can be met by immediate saturation and padding. The interval program and paper argument justify the actual strips, timing and observations. It concerns one evaluation at the detector inputs. Silicon performance and arbiter correctness remain open.

## What is being timed

Each drain drives an ideal falling-threshold detector. During evaluation an input nMOS discharges each load and an off reset pMOS remains attached. The drains share one 1 fF capacitor. A labels the higher input. The schematic omits the ideal detectors.

```text
         1 V                         1 V
          |                           |
     pMOS, off                   pMOS, off
          |                           |
          A ------+--- 1 fF --+------ B
          |       |           |       |
       nMOS      C_A         C_B    nMOS
       high       |           |      low
          |       |           |       |
         GND     GND         GND     GND
```

| Quantity | Allowed during the evaluation |
|---|---|
| Applied inputs | Held at m ± d/2, mean m in [600, 750] mV, difference d in [0, 300] mV |
| Gate shifts | Four independent constant series voltage offsets in [−30, 30] mV, including the two reset gates nominally at 1 V |
| Grounded loads | Independently 9.5–10.5 fF, in addition to device charge |
| Initial drain voltages | Independently 0.99–1.00 V, after switching |
| Falling thresholds | Independently 0.48–0.52 V, fixed |
| Devices | 1 µm × 45 nm drawn, fixed PTM-based comparison law, ideal 1 V rails, bodies tied to sources, 27 °C |
| Required behavior | A crosses by 30 ps and B has still not crossed 2 ps after A |

**Launch is an assumption.** Holding the evaluation inputs throughout reset cannot establish these starts in DC. Even with both reset gates driven to ground, the higher input branch draws a net current above 0.644 mA everywhere in the 0.99–1 V start interval for the guaranteed input range. The [separate reset check](reset_test.cpp) tests this limitation. A real implementation would need to establish launch conditions, for instance by sequencing the inputs and accounting for switching charge.

**No receiver is supplied.** The result times ideal threshold crossings. A receiver that can use the 2 ps lead is a separate assumption.

**The offset box has almost no room at 227.90 mV.** Take a 750 mV mean and let the two n-gate shifts reach −30.035 mV on A and +30.035 mV on B, 0.035 mV outside the box. The shifted n gates are then 833.915 and 666.085 mV, exactly those of the [failing case](METHOD.md#1-events-and-a-legal-failure) at 227.83 mV. With its other values unchanged the two circuits are identical, so the 2 ps separation fails there too.

**This result does not connect to the SRAM results into one read chain.** The [hold certificate](https://github.com/dIHlHIb/sram-hold-charge-certificate) needs the word line off, the [column certificate](https://github.com/dIHlHIb/sram-voltage-temperature-read-window) gives voltages on unloaded lines, and neither establishes the held inputs and the drain voltages at launch assumed here, so no path from a stored bit to a latched decision is proved.

The evaluation model omits input switching, clock feedthrough after launch, receiver kickback, jitter, supply and temperature variation, noise, wiring beyond the stated capacitors, regeneration, repeated cycles and yield. The 2 ps requirement is an assumed interface specification. The transistor equations are a fixed comparison law, with no claim of equivalence to a foundry process or a simulator.

## Replay offline

Use a writable checkout, Python 3.9+, a C++17 compiler with strict IEEE binary64 arithmetic, and Lean 4.19.0 with its standard library. Tested on macOS arm64 with Apple Clang. Set `CXX` or `LEAN` to select an executable. Allow about 80 MB of temporary files and at least 1.2 GB of disk headroom.

Download **45 nm PTM, HP** under Bulk CMOS Models from [UMN](https://mec.umn.edu/ptm/) ([file](https://drive.google.com/file/d/1H5eUrlxDpi2Sdmf5W9rCsjBRjttYPFZs/view)). Keep the original bytes outside the checkout. The required SHA-256 is `c9ed2e513523c57a76912a35b2860cb85e4aaa3402b69757d84efa9cc2fb8410`. Neither the card nor its extracted parameters are distributed.

```sh
nice -n 15 python3 replay.py ../45nm_HP.pm
```

The command checks the card and six source hashes, builds all programs, runs the searches, regenerates and audits both ledgers, compares them to [pinned digests](evidence.sha256), regenerates [Checked.lean](Checked.lean) byte for byte and runs Lean. It also requires Lean to reject a one-number change to the gate cover. The temporary directory is removed on exit. Success ends with `PASS   227.83 mV fails   |   227.9 through 300 mV pass`.

## Proof versus simulation

| Evidence | What it establishes |
|---|---|
| [Interval program](cert.cpp) and [analytic proof](METHOD.md) | Uniform sufficiency and one timing failure in the stated law, subject to the arithmetic assumptions |
| [Integer audit](audit.py) and [Lean](Checked.lean) | Row arithmetic in Python, then gate/load coverage, aggregate budgets and conditional conclusions in Lean. The device inequalities, calculus and connection of actual paths to the Lean hypotheses remain external. |
| [Screening and direct integration](search.cpp) | In 4,096 uniform draws the largest estimated requirement was 189.606 mV. Endpoint search and refinement found about 227.84160 mV. |
| [Implicit charge simulation](charge.cpp) | The same corner gives about 227.84160 mV using terminal charge values. |
| [Separate simulator](probe.cpp) and [drain checks](spot.cpp) | 78,944 trials strictly above 227.9 mV found no failure. A separate scalar calculation placed the local crossing at about 227.841597 mV. |

The sufficient setting exceeds the strongest simulated requirement found by about **0.05840 mV (0.02563%)**. This compares a proved setting with a numerical estimate. Only the two certificates give a rigorous bracket.

## What transferred

The [SRAM source and licenses](ORIGIN.md) supply the card reader, device equations, interval arithmetic and derivatives unchanged. The proof reuses the idea of testing local inequalities on boxes. The circuit balances, use of one drop as a clock, switch to elapsed time, lower bound for the failing case, partitions and Lean checker were built for this problem. This demonstrates transfer beyond bistable storage to one monotone two-node circuit. A reversing reference node defeats this choice of clock. More states and less correlation can make the tables much larger. See [proof, limits and related work](METHOD.md).
