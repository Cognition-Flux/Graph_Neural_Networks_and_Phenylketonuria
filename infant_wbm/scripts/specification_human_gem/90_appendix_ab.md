## Appendix A. The table of limits

`config/liver_fasting_bounds.csv`, {{ len(bounds_csv) }} rows. Values are in the unit of the source; (E:units) turns them into mmol/gDW/h. A dash means that the side keeps the limit of the network.

{{ bounds_appendix() }}

## Appendix B. The corrections of Human-GEM

`config/human_gem_corrections.csv`, {{ len(corrections_csv) }} rows for 192 reactions; a reaction may need more than one. Each row is applied only if the equation of the release is still the one written there.

{{ corrections_appendix() }}
