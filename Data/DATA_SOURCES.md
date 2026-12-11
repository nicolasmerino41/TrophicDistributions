# Data sources and attribution

The empirical data accompanying *When trophic interactions affect species distributions* were compiled from the sources below. Please cite the original data authors and relevant dataset publications when reusing these data, as well as this study when using its processed compilation.

## Original sources

### ThermoFresh

- **File:** `thermtol_comb_final.csv`.
- **Citation:** Bayat, H. S., et al. (2025). Global thermal tolerance compilation for freshwater invertebrates and fish. *Scientific Data*, 12, 1488. https://doi.org/10.1038/s41597-025-05832-w
- **Source:** [ThermoFresh repository](https://github.com/hsbayat/ThermoFresh); [archived dataset](https://doi.org/10.5281/zenodo.14056760).
- **Use here:** Thermal tolerance measurements, selected and harmonised by species and thermal metric.

### GlobTherm

- **File:** `GlobalTherm_upload_02_11_17.csv`.
- **Citation:** Bennett, J. M., et al. (2018). GlobTherm, a global database on thermal tolerances for aquatic and terrestrial organisms. *Scientific Data*, 5, 180022. https://doi.org/10.1038/sdata.2018.22
- **Dataset:** https://doi.org/10.5061/dryad.1cv08
- **Use here:** Thermal tolerance records harmonised to the metrics used in this study.

### Comte and Olden (2017)

- **File:** `Comte_Olden_Data_Imputed.csv`.
- **Citation:** Comte, L., & Olden, J. D. (2017). Climatic vulnerability of the world's freshwater and marine fishes. *Nature Climate Change*, 7, 718-722. https://doi.org/10.1038/nclimate3382
- **Use here:** Fish CTmax estimates from the imputed dataset, harmonised to species names.

### Global Biotic Interactions (GloBI)

- **Citation:** Poelen, J. H., Simons, J. D., & Mungall, C. J. (2014). Global Biotic Interactions: An open infrastructure to share and analyze species-interaction datasets. *Ecological Informatics*, 24, 148-159. https://doi.org/10.1016/j.ecoinf.2014.08.005
- **Source:** https://www.globalbioticinteractions.org/; interaction API: https://api.globalbioticinteractions.org/interaction.csv
- **Use here:** Recorded feeding interactions queried through the `eats` umbrella, used to identify consumer-resource pairs and estimate recorded consumer in-degree.
- **Attribution and terms:** See [GloBI's citation guidance](https://www.globalbioticinteractions.org/about#how-to-cite-globi).

### Tetra-EU 1.0

- **File:** `TetraEU_pairwise_interactions.csv`.
- **Citation:** Maiorano, L., Montemaggiori, A., Ficetola, G. F., O'Connor, L., & Thuiller, W. (2020). TETRA-EU 1.0: A species-level trophic metaweb of European tetrapods. *Global Ecology and Biogeography*, 29, 1452-1457.
- **Dataset:** https://doi.org/10.5061/dryad.jm63xsj7b
- **Use here:** Species-level consumer-resource links for the empirical degree and thermal-alignment analyses.

## Processed data supplied with this study

`ThermalAnalysis/BuildThermalDataset.R` generates the following files from the sources above:

| File | Contents |
| --- | --- |
| `thermal_traits_long.csv` | Retained thermal records with source labels and source-record identifiers. |
| `thermal_species_master.csv` | Harmonised species, source-specific thermal summaries and selected trait values. |
| `thermal_recorded_interactions.csv` | Recorded trophic pairs, including pairs without thermal data, with available study provenance. |
| `thermal_interactions_master.csv` | Analysis-ready interactions with consumer and resource thermal values. |
| `thermal_consumer_coverage.csv` | Recorded resource counts and coverage by thermal metric. |
| `thermal_data_manifest.csv` | Source information, selection rules and record counts. |
