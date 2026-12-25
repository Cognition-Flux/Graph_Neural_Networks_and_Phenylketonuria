# The Human-GEM liver graph: full specification

This file defines the final result of the Human-GEM sampling project: a graph of human metabolism that carries simulated reaction rates of a liver after a night of fasting, healthy and with phenylketonuria (PKU). It says what the object is, element by element, and how each number in it was produced.

Three words are used throughout. A **flux** is the rate of one reaction, in mmol per gram of dry liver and hour. A **run** is one simulated liver: one set of limits on the fluxes and one random seed. A **draw** is one complete set of fluxes taken at random from all the sets that the limits allow.

| If you want | Read |
|---|---|
| the object in one page | [1](#1-the-object-at-a-glance) |
| symbols, units, data types, placeholders | [2](#2-notation-units-data-types-and-placeholders) |
| where the data come from | [3](#3-data-sources) |
| the network, genes and limits | [4](#4-the-network), [5](#5-genes-gene-rules-enzymes-and-expression), [6](#6-the-limits-of-the-fluxes) |
| the algorithms, with pseudocode | [7](#7-preparing-the-polytope), [8](#8-the-sampler), [9](#9-removing-loops), [10](#10-the-checks-of-a-run), [11](#11-runs-files-and-the-chain-of-hashes) |
| the graph and what each node carries | [12](#12-the-graph), [13](#13-chemistry-of-the-compounds), [14](#14-thermodynamics), [15](#15-proteins-and-their-structures), [16](#16-texts-ontologies-and-diseases) |
| how to use it for learning | [17](#17-using-the-graph-for-learning) |
| evidence that it is right | [18](#18-the-checks-of-the-graph), [19](#19-analyses), [20](#20-results) |
| what it rests on and where it stops | [21](#21-assumptions), [22](#22-limits) |
| how to rebuild it and what must come out | [23](#23-how-to-rebuild-it), [24](#24-what-a-rebuilt-object-must-show) |
| complete lists | [appendices A to H](#appendix-a-the-table-of-limits) |

**How the numbers got here.** `scripts/specification_human_gem.py` writes this file. Tables come from the frozen inputs, the saved runs and the graph; the text is in `scripts/specification_human_gem/`. With `--check` the script reports whether this file still agrees with the data. Equations are numbered (E1), (E2) and so on, algorithms (A1), (A2), and assumptions (H1), (H2).

**Two companions.** `reports/Sampling Human-GEM - healthy and PKU liver.md` discusses the results. `reports/Sampling Human-GEM - data dictionary of the graph.md` is the short card that travels with the graph.

**One warning before any number.** The PKU liver was made from the healthy one by changing the limits of six reactions, with values that we chose from published ones. What the graph shows about PKU follows from those changes and from the balances of mass. It is a consistent picture, not a discovery and not patient data.
