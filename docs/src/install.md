# Installation

This page takes you from nothing to a working Nodiv: installing Julia, setting
up VS Code to work with it, and adding Nodiv and its companion packages. If you
already use Julia, `] add Nodiv` is all you need.

## Installing Julia

Install Julia with juliaup, the official installer, which also keeps Julia up
to date. See [julialang.org/downloads](https://julialang.org/downloads/) for
details.

- **Windows**: install Julia from the Microsoft Store, or run this in a
  command prompt:

  ```
  winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
  ```

- **macOS and Linux**: run this in a terminal:

  ```
  curl -fsSL https://install.julialang.org | sh
  ```

Then open a new terminal and type `julia` to check that it starts. On Windows,
do this once before going on, as the first start finishes the installation.

## Working in VS Code

[VS Code](https://code.visualstudio.com/) with the
[Julia extension](https://marketplace.visualstudio.com/items?itemName=julialang.language-julia)
is the most widely used editor for Julia, much like RStudio for R.

1. Install VS Code.
2. Open the Extensions view (`Ctrl+Shift+X`, or `Cmd+Shift+X` on macOS), search
   for **Julia** and install the extension by julialang. It finds the Julia
   installed by juliaup without further set-up.
3. Open the folder you will work in (*File > Open Folder*), and start Julia
   with *Julia: Start REPL* from the Command Palette (`Ctrl+Shift+P`, or
   `Cmd+Shift+P`). `Shift+Enter` sends the current line or selection of a
   script to the REPL.
4. Nodiv analyses the nodes of a tree in parallel, so let Julia use all your
   cores: in *Settings*, search for `julia.NumThreads`, set it to `auto` and
   restart the REPL. `Threads.nthreads()` shows how many threads Julia has.

The [extension's documentation](https://www.julia-vscode.org/docs/stable/)
describes the rest of its features, such as the plot pane, the workspace view
of variables and the debugger.

## Installing Nodiv

Packages are installed from the package mode of the REPL, which you enter by
typing `]` and leave with backspace. It is good practice to keep one
environment per project, which records the packages and versions the project
uses: `activate .` makes the folder you work in such an environment.

```
pkg> activate .
pkg> add Nodiv SpatialEcology Phylo
```

[SpatialEcology](https://github.com/EcoJulia/SpatialEcology.jl) holds the
species distributions and [Phylo](https://github.com/EcoJulia/Phylo.jl) the
phylogeny. To use Nodiv's plot recipes, also add
[Plots](https://docs.juliaplots.org/latest) (`add Plots`). The
[Quick start](tutorial.md) also uses CSV and DataFrames to read the data.

Then load the packages in the REPL:

```julia
using Nodiv, SpatialEcology, Phylo
```

The first installation and the first `using` take a few minutes, as Julia
compiles the packages; later sessions start much faster.

## Installing NodivMakie

[NodivMakie](https://github.com/mkborregaard/NodivMakie.jl) draws Nodiv's
results with [Makie](https://docs.makie.org/stable/): an interactive explorer
in which clicking a node of the tree shows its SOS map, and figures of the
ordinations and clusters of nodes. It is not in the General registry, so add
it by its address, together with a Makie backend: GLMakie for interactive
windows, or CairoMakie for figures saved to files.

```
pkg> add https://github.com/mkborregaard/NodivMakie.jl
pkg> add GLMakie
```

## Coming from R

If you have used the R package nodiv, see
[Coming from the R package nodiv](rnodiv.md) for how its functions correspond
to Nodiv's.
