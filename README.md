# Open source

Open-source software by [Koushik Das](https://github.com/nabvian), organised by kind, then by language or type.

Website: [nabvian.github.io/opensource](https://nabvian.github.io/opensource/)

## Libraries

Code that other programs call.

| Language | Project | What it does | Licence | Live |
|---|---|---|---|---|
| Rust | [Spectrix](libraries/rust/spectrix/) | X-ray spectrum toolkit: tube spectra, filtration, half-value layers, kerma and beam quality, on open physics data | MIT | [project page](https://nabvian.github.io/opensource/libraries/rust/spectrix/) |
| Python | [Graphspace](libraries/python/graphspace/) | Typed computational graphs with resource contracts, memory planning, structured failures and execution evidence | Apache-2.0 | [playground](https://nabvian.github.io/graphspace/) |

## Tools

Programs you run. None yet.

## Open core

The open part of a larger system. The rest of the system is private.

| Language | Project | What is open | Licence | Live |
|---|---|---|---|---|
| Rust | [ORPHARA engine](open-core/rust/orphara-engine/) | The disease-blind reasoning engine for rare-disease decision support; the medical knowledge lives outside it | AGPL-3.0 | [demo](https://nabvian.github.io/orphara-engine/) |
| TypeScript | [CARETRACE core](open-core/typescript/caretrace-core/) | The deterministic reasoning core for evidence audit of fragmented medical records | AGPL-3.0 | [demo](https://nabvian.github.io/caretrace-demo/) |

## Projects

Complete research projects: code, data and results together.

| Type | Project | What it does | Licence | Live |
|---|---|---|---|---|
| Benchmark | [Q-BenchMed](projects/benchmarks/qbenchmed/) | Quantum versus classical optimisation on a real biomarker-selection problem; every solver gets the identical QUBO | AGPL-3.0 | [demo](https://nabvian.github.io/qbenchmed/) |

## Open data

Results and data released openly. The code that produced them is not open.

| Project | What is open | Licence | Live |
|---|---|---|---|
| [UMNA benchmark results](open-data/umna-benchmarks/) | Preregistrations, raw results and provenance for UMNA 0.1.0 | CC BY 4.0 | [viewer](https://nabvian.github.io/umna-benchmarks/) |

## How this repository works

- **Spectrix** lives here directly.
- **Every other project** is linked in as a git submodule pointing to its own repository. Each keeps its own history, issues, releases and live site.
- **To fetch everything:**

  ```bash
  git clone --recurse-submodules https://github.com/nabvian/opensource.git
  ```

## Layout

```text
libraries/
  rust/spectrix
  python/graphspace
tools/
open-core/
  rust/orphara-engine
  typescript/caretrace-core
projects/
  benchmarks/qbenchmed
open-data/
  umna-benchmarks
```

## Licence

Each project carries its own licence, shown above and in its `LICENSE` file. Anything in this repository without its own licence is released under the MIT licence (see [`LICENSE`](LICENSE)).

None of the clinical projects is a medical device. They are research prototypes and provide no diagnosis or treatment advice.
