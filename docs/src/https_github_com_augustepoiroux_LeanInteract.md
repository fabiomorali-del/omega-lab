## Repository

- Public, MIT License
- Website: https://augustepoiroux.github.io/LeanInteract/
- Stars: 139 · Watchers: 3 · Forks: 14
- Default branch: main · Releases: 37 · Tags: 49
- Created: 2025-02-05

# LeanInteract

[![Documentation](https://camo.githubusercontent.com/73f4a82762360b36bc90d551ddfebb794ec95d13fb4d5610bc0e22d7be0a437e/68747470733a2f2f696d672e736869656c64732e696f2f62616467652f646f63732d6c61746573742d707572706c652e737667)](https://augustepoiroux.github.io/LeanInteract/) [![PyPI version](https://camo.githubusercontent.com/8e9b0c8599eabca71f9841ab793edd98b626f84d4b8b2556d5205ea086720d7e/68747470733a2f2f696d672e736869656c64732e696f2f707970692f762f6c65616e2d696e7465726163742e737667)](https://pypi.org/project/lean-interact/) [![PyPI downloads](https://camo.githubusercontent.com/a4ad9d04b0cdf10092f187080ad85d38babc3b60f9beef7100e5f1f1de97087d/68747470733a2f2f696d672e736869656c64732e696f2f706570792f64742f6c65616e2d696e7465726163742e737667)](https://pypi.org/project/lean-interact/) [![Python 3.10+](https://camo.githubusercontent.com/790d890c9d85d332a0c1104ab6fc99cf98b27ab8ea2e073548388f5123f56bae/68747470733a2f2f696d672e736869656c64732e696f2f62616467652f707974686f6e2d332e31302b2d626c75652e737667)](https://www.python.org/downloads/) [![License: MIT](https://camo.githubusercontent.com/e2ec9f9b84cbfa4a84d3c943ea5dcaf295c8cee0c665120898bd30ca552b1e39/68747470733a2f2f696d672e736869656c64732e696f2f62616467652f4c6963656e73652d4d49542d79656c6c6f772e737667)](https://opensource.org/licenses/MIT)

**LeanInteract** is a Python package designed to seamlessly interact with Lean 4 through the [Lean REPL](https://github.com/leanprover-community/repl).

Check the [documentation](https://augustepoiroux.github.io/LeanInteract/) for detailed usage and examples.

## Key Features

- **🔗 Interactivity**: Execute Lean code and files directly from Python.
- **🚀 Ease of Use**: LeanInteract abstracts the complexities of Lean setup and interaction.
- **💻 Cross-platform**: Works on Windows, macOS, and Linux operating systems.
- **🔧 Compatibility**: Supports all Lean versions between `v4.8.0-rc1` and `v4.36.0-rc1`.
  - We backport the latest features of Lean REPL to older versions of Lean (see [fork](https://github.com/augustepoiroux/repl)).
- **📦 Temporary Projects**: Easily instantiate temporary Lean environments.
  - Useful for experimenting with benchmarks depending on [Mathlib](https://github.com/leanprover-community/mathlib4) like [ProofNet#](https://huggingface.co/datasets/PAug/ProofNetSharp) and [MiniF2F](https://github.com/yangky11/miniF2F-lean4).
- **🧾 Data extraction (new in v0.9.0)**: Extract declarations and info trees for analysis and dataset building.
- **⚡ Incremental + Parallel elaboration (new in v0.9.0)**: Automatically reuse partial computations from previous commands, and enable `Elab.async` for faster processing.

## Table of Contents

- Key Features
- Installation and Setup
- Script examples
- Usage
  - Basic example
  - Tactic mode
  - Custom Lean configuration
    - Specific Lean version
    - Existing Lean projects
    - Temporary project with dependencies
    - Fine-grained temporary project
- Available Queries
  - Command
  - FileCommand
  - ProofStep
  - Environment Pickling
  - ProofState Pickling
- Helper Commands
- Advanced options
  - LeanServer
  - Custom Lean REPL
- Similar tools
- Troubleshooting
- Citation
- License

## Installation and Setup

You can install the LeanInteract package using the following command:

```
pip install lean-interact
```

Requirements:

- Python >= 3.10
- git
- [Lean 4](https://leanprover-community.github.io/get_started.html)
  - **Tip:** use the cross-platform `install-lean` command from LeanInteract.
  - Your `elan` version should be at least `4.0.0` (`elan --version`).

## Script examples

In the [`examples`](/augustepoiroux/LeanInteract/blob/main/examples) directory, you will find a few scripts demonstrating how to use LeanInteract.

- [`proof_generation_and_autoformalization.py`](/augustepoiroux/LeanInteract/blob/main/examples/proof_generation_and_autoformalization.py): use [DeepSeek-Prover-V1.5](https://arxiv.org/abs/2408.08152), [Goedel-Prover](https://goedel-lm.github.io/), and other models on [MiniF2F](https://github.com/yangky11/miniF2F-lean4) and [ProofNet#](https://huggingface.co/datasets/PAug/ProofNetSharp) benchmarks.
- [`beq_plus.py`](/augustepoiroux/LeanInteract/blob/main/examples/beq_plus.py): run the autoformalization [BEq+](https://arxiv.org/abs/2406.07222) metric on the [ProofNetVerif](https://huggingface.co/datasets/PAug/ProofNetVerif) benchmark.
- [`type_check.py`](/augustepoiroux/LeanInteract/blob/main/examples/type_check.py): optimize type checking using environment states.

## Usage

Full documentation is available [here](https://augustepoiroux.github.io/LeanInteract/).

### Basic example

The following code will use the default Lean version (latest available):

```
from lean_interact import LeanREPLConfig, LeanServer, Command

config = LeanREPLConfig(verbose=True) # download and build Lean REPL
server = LeanServer(config) # start Lean REPL
server.run(Command(cmd="theorem ex (n : Nat) : n = 5 → n = 5 := id"))
```

Output

```
CommandResponse(
  env=0,
  messages=[
    Message(start_pos=Pos(line=1, column=0),
    end_pos=Pos(line=1, column=42),
    data='Goals accomplished!',
    severity='info')
  ]
)
```

Iterate on the environment state:

```
server.run(Command(cmd="example (x : Nat) : x = 5 → x = 5 := by exact ex x", env=0))
```

Output

```
CommandResponse(
  env=1,
  messages=[
    Message(start_pos=Pos(line=1, column=0),
    end_pos=Pos(line=1, column=50),
    data='Goals accomplished!',
    severity='info')
  ]
)
```

See Available Queries for all available commands.

Note

The initial invocation of `LeanREPLConfig` might take some time as it downloads and builds Lean REPL. Future executions with identical parameters will be significantly quicker due to caching.

### Tactic mode

Warning

This feature is experimental in Lean REPL and may not work as expected: some valid proofs might be incorrectly rejected. Please report any issues you encounter [here](https://github.com/leanprover-community/repl/issues).

First, let's run a command to create a theorem with a `sorry` proof:

```
server.run(Command(cmd="theorem ex (n : Nat) : n = 5 → n = 5 := sorry"))
```

Output

```
CommandResponse(
  sorries=[
    Sorry(start_pos=Pos(line=1, column=40),
    end_pos=Pos(line=1, column=45),
    goal='n : Nat\n⊢ n = 5 → n = 5',
    proof_state=0)
  ],
  env=0,
  messages=[
    Message(start_pos=Pos(line=1, column=8),
    end_pos=Pos(line=1, column=10),
    data="declaration uses 'sorry'",
    severity='warning')
  ]
)
```


[... middle omitted — see footer ...]


   ```
   error: external command 'git' exited with code 128
   ERROR    Failed during Lean project setup: Command '['lake', 'update']' returned non-zero exit status 1.
   ```

   To resolve this, you can enable long paths in Windows 10 and later versions. For more information, refer to the [Microsoft documentation](https://learn.microsoft.com/en-us/windows/win32/fileio/maximum-file-path-limitation). Alternatively, run the following command in a terminal with administrator privileges:

   ```
   New-ItemProperty -Path "HKLM:\SYSTEM\CurrentControlSet\Control\FileSystem" -Name LongPathsEnabled -Value 1 -PropertyType DWord -Force
   git config --system core.longpaths true
   ```

## Citation

If you use LeanInteract in your research, please cite it as follows:

```
@software{leaninteract,
  author = {Poiroux, Auguste and Kuncak, Viktor and Bosselut, Antoine},
  title = {LeanInteract: A Python Interface for Lean 4},
  url = {https://github.com/augustepoiroux/LeanInteract},
  year = {2025}
}
```

## License

This project is licensed under the MIT License - see the [LICENSE](/augustepoiroux/LeanInteract/blob/main/LICENSE) file for details.

## Files

[.devcontainer/](https://github.com/augustepoiroux/LeanInteract/tree/main/.devcontainer), [.github/](https://github.com/augustepoiroux/LeanInteract/tree/main/.github), [docs/](https://github.com/augustepoiroux/LeanInteract/tree/main/docs), [examples/](https://github.com/augustepoiroux/LeanInteract/tree/main/examples), [src/lean\_interact/](https://github.com/augustepoiroux/LeanInteract/tree/main/src/lean_interact), [tests/](https://github.com/augustepoiroux/LeanInteract/tree/main/tests), [.gitignore](https://github.com/augustepoiroux/LeanInteract/blob/main/.gitignore), [LICENSE](https://github.com/augustepoiroux/LeanInteract/blob/main/LICENSE), [README.md](https://github.com/augustepoiroux/LeanInteract/blob/main/README.md), [mkdocs.yml](https://github.com/augustepoiroux/LeanInteract/blob/main/mkdocs.yml), [pyproject.toml](https://github.com/augustepoiroux/LeanInteract/blob/main/pyproject.toml), [uv.lock](https://github.com/augustepoiroux/LeanInteract/blob/main/uv.lock)

──────── [TRUNCATED] ────────
Showing 6,705 chars (head) + 2,147 chars (tail) of 18,159 total clean characters.
Full text saved to: /home/fabio/.hermes/cache/web/github.com-cf3a384608.md
To read the omitted middle: read_file path="/home/fabio/.hermes/cache/web/github.com-cf3a384608.md" offset=169 limit=200  (the file is the complete page; raise/lower offset to page through it).
─────────────────────────────