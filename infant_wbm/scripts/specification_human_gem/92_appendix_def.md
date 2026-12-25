## Appendix D. Dictionary of the tensors

Every array of the graph, with its shape, type, role, unit and meaning. An attribute whose name ends in `_mask` (not listed) is True where the value is known. "Known" is the share of rows with a value. When a cell of a table holds several values, they are separated by a semicolon.

### D.1 `graph.safetensors`

{{ dictionary('graph.safetensors') }}

### D.2 `structures.safetensors` and `detail.safetensors`

First `structures.safetensors`, the molecules and the proteins:

{{ dictionary('structures.safetensors') }}

Then `detail.safetensors`, the details of energies, gene rules and articles:

{{ dictionary('detail.safetensors') }}

### D.3 `fluxes/run_<run_id>.safetensors`

One file per run; the shapes are in [12.6](#126-the-files-of-draws).

{{ dictionary('fluxes/') }}

## Appendix E. Dictionary of the tables

{{ table_columns() }}

## Appendix F. Labels of codes and columns

Code 0 of every attribute that ends in `_code` is "unknown". The table `vocab` holds this list in full.

{{ vocabulary() }}
