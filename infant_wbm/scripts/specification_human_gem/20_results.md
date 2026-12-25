## 20. Results

These are the expected results of the object. The report `reports/Sampling Human-GEM - healthy and PKU liver.md` discusses them with figures. Fluxes in this section are in µmol/gDW/h, a thousand times smaller than the unit of the files.

### 20.1 The average liver

{{ phe_table() }}

{{ causes_text() }}

### 20.2 How far does the change reach?

{{ reach_text() }}

### 20.3 The 20 people

{{ people_text() }}

{{ people_table() }}

### 20.4 Predicting a measured flux

{{ left_out_close }} fluxes are close by (E:leftout). The three phenylalanine fluxes among them are tied by one balance: leaving one out, the other two fix it, so they are not independent evidence.

{{ prediction_table() }}

### 20.5 How much depends on our choices

{{ sensitivity_table() }}

By the size of the flux in the base run, with the median ratio and the share that differs by more than 10 %:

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
