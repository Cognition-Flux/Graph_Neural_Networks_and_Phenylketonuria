## Appendix A. The table of limits

`config/liver_fasting_bounds.csv`, {{ len(bounds_csv) }} rows. Values are in the unit of the source; (E:units) turns them into mmol/gDW/h. An empty "Most" means that this side keeps the limit of the network; only `MAR06627` has one. "Since" is the version of the instance in which the row was added. Within a condition the later row replaces the earlier one.

{{ bounds_appendix() }}

## Appendix B. The corrections of Human-GEM

`config/human_gem_corrections.csv`, {{ len(corrections_csv) }} rows for {{ corrections_csv['id'].nunique() }} reactions: `MAR04654` and `MAR08740` have one row per release. The table joins the rows that share a reason. If the equation of a reaction in the release is not the one that the row expects, the build stops.

{{ corrections_appendix() }}
