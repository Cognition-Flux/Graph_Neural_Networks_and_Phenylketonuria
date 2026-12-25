## 20. Results

These are the expected results of the object. The report `reports/Sampling Human-GEM - healthy and PKU liver.md` discusses them with figures. Fluxes in this section are in µmol/gDW/h, a thousand times smaller than the unit of the files.

Sections 20.1 and 20.4 give medians of the draws of one run, 20.3 means over people of the mean of each run, and 20.5 and 20.6 means of the draws. So the same flux can differ in the last digit: the two acids together are 0.107 as a median and 0.103 as a mean in the healthy liver.

### 20.1 The average liver

Median of the 10,240 draws of seed 1, with the 5 % and 95 % quantiles.

{{ phe_table() }}

{{ causes_text() }}

### 20.2 How far does the change reach?

{{ reach_text() }}

### 20.3 The 20 people

{{ people_text() }}

{{ people_table() }}

### 20.4 Predicting a measured flux

{{ left_out_close() }} fluxes are close by (E:leftout), and in {{ int(saved('prediction_left_out')['covers'].sum()) }} the measured mean lies between the 5 % and 95 % quantiles. Three of the close ones are fluxes of phenylalanine, tied by one balance: what the liver takes up goes to PAH, to the transamination and to protein. Leaving one out, the others fix it, so they are not independent evidence.

{{ prediction_table() }}

### 20.5 How much depends on our choices

{{ replicates_text() }} The share of fluxes that differ by a tenth is {{ f"{100 * saved('replicates')['changed_by_a_tenth'].min():.1f} to {100 * saved('replicates')['changed_by_a_tenth'].max():.1f} %" }}; this is the noise to compare the table with.

{{ sensitivity_table() }}

By the size of the flux in the base run, with the median ratio and the share that differs by more than 10 %. The head of each column has the number of fluxes in the first row; the other rows have nearly as many:

{{ size_table() }}

{{ altpku_text() }}

### 20.6 The split of the two acids

{{ split_table() }}

The sum is firm and the parts are not: use the sum.

### 20.7 Learning

{{ learning_text() }}

### 20.8 Tests of the network

{{ saved_table("acceptance", dict(test="Test", network="Network", count="Holds", of="Of"), 0) }}

For "impossible conversions", fewer is better; for the functions, more.

{{ inborn_text() }}

{{ ranges_table() }}

{{ vldl_text() }}
