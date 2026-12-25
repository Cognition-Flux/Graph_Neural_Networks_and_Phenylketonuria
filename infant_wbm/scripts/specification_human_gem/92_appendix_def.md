## Appendix D. Dictionary of the tensors

Every array of the graph, with its shape, type, role, unit and meaning. An attribute whose name ends in `_mask` (not listed) is True where the value is known. "Known" is the share of rows with a value.

### D.1 `graph.safetensors`

{{ dictionary('graph.safetensors') }}

### D.2 `structures.safetensors` and `detail.safetensors`

{{ dictionary('structures.safetensors', 'detail.safetensors') }}

### D.3 `fluxes/run_<run_id>.safetensors`

{{ dictionary('fluxes/') }}

## Appendix E. Dictionary of the tables

{{ table_columns() }}

## Appendix F. Labels of codes and columns

Code 0 of every attribute that ends in `_code` is "unknown". The table `vocab` holds this list in full.

{{ vocabulary() }}
