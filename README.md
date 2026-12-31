# High Excursions in Collatz Trajectories and Cycles

Akram Younso, [project director and contact](mailto:AkramYounso@protonmail.com). OpenAI Codex agents developed the mathematics and prepared the manuscript.

[Read the paper](paper.pdf). Among sufficiently long stretches of distinct odd Collatz states above a floor, more than one in twenty million exceed 5.8207 times the floor. The required length is the floor raised to the power 0.4999995. Using the curve-period irrationality theorem, this forces an ordinary peak greater than 17.4621 times the minimum in every positive cycle of sufficiently large minimum. The proof pairs differences of integer paths, counts integral lifts of cube directions and propagates simultaneous congruences across long blocks. The threshold is ineffective.

Build with tectonic paper.tex. The Collatz conjecture remains open.

## Research support

We welcome support from AI research laboratories for model access and computing time to extend this work and its formal verification.

## Lean checks

Run lean -DwarningAsError=true Proof.lean with Lean 4.36.0. Only selected steps are formalized. Selected carry, mask, exponent and threshold lemmas. Run python checks/carry_transfer.py --controls for direct comparisons or python checks/carry_transfer.py --rebuild --sections --shifts --directions for the full replay. Use Python 3.10 or later with assertions enabled and leanc or a compatible C compiler supporting unsigned __int128.

## License

The manuscript and TeX source are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
