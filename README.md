# Greenlandic gut metagenome

The scripts of analyses in the Greenland gut metagenome research: *The gut microbiome in Greenlanders is shaped by a host genetic sucrase-isomaltase loss-of-function variant and diet*

## Analysis scripts

| Methods section | Script | Analysis purpose |
| --- | --- | --- |
| 1. Metagenome sequence quality control | [`01_read_qc.sh`](01_read_qc.sh) | Trims and quality-filters paired-end reads, then removes both mates when either read maps to the human reference under the host-depletion criterion. |
| 2. Host genetic ancestry | [`02_host_ancestry.sh`](02_host_ancestry.sh) | Reapplies variant quality filters in participants with gut metagenomes and calculates ten host-genotype principal components from pre-pruned variants to account for population structure. |
| 3. Metagenome taxonomic profiling | [`03_taxonomic_profiles.sh`](03_taxonomic_profiles.sh) | Estimates bacterial relative abundance at the species, genus, family, and phylum levels with Kraken2 and Bracken, and generates a supporting MetaPhlAn profile. |
| 4. Functional profiling | [`04_functional_profiles.sh`](04_functional_profiles.sh) | Profiles gene families and MetaCyc pathways, normalizes pathway abundance, and separates community totals from taxon-specific contributions. |
| 5. Species selection | [`05_species_selection.R`](05_species_selection.R) | Uses prevalence and mean relative abundance to select species for mGWAS and downstream analyses. Downstream selection considers both the full sample and the genotype groups. |
| 6. Diversity | [`06_diversity.R`](06_diversity.R) | Calculates Shannon diversity across all bacteria and uses weighted UniFrac distances and principal coordinate analysis to describe differences in community composition across samples, for all samples and for the population-survey samples only. |
| 7. mGWAS analysis | [`07_gwas.01_prepare.R`](07_gwas.01_prepare.R) | Prepares abundance phenotypes by taxonomic rank using the centered log-ratio (CLR) transform, with and without sex-stratified rank-based inverse normal transformation (RINT). |
| 7. mGWAS analysis | [`07_gwas.02_GEMMA.sh`](07_gwas.02_GEMMA.sh) | Builds genetic relationship matrices and tests host variant associations with bacterial abundance under additive, recessive, and dominant models adjusted for age and sex. |
| 8. Circular tree plot | [`08_circular_tree.01_prepare.R`](08_circular_tree.01_prepare.R) | Prepares CLR- and RINT-transformed bacterial abundance phenotypes and covariates for the reciprocal SI and LCT association tests. |
| 8. Circular tree plot | [`08_circular_tree.02_GEMMA.sh`](08_circular_tree.02_GEMMA.sh) | Tests the SI and recoded LCT variants against microbial abundances, adjusting each test for the other locus, age, and sex. |
| 8. Circular tree plot | [`08_circular_tree.03_plot.R`](08_circular_tree.03_plot.R) | Applies Benjamini–Hochberg correction to the association results and maps signed SI and LCT effects onto circular taxonomic trees. |
| 9. Association testing between genotype groups | [`09_genotype_groups.R`](09_genotype_groups.R) | Compares four *Bifidobacterium* species across SI, LCT, and reference groups using age-, sex-, and PC-adjusted CLR models. Summarizes group differences in raw abundance and fold change. |
| 10. Dietary factors | [`10_sugar_dairy_bacteria.R`](10_sugar_dairy_bacteria.R) | Tests added sugar and dairy consumption as proxies for sucrose and lactose intake. Estimates species-level associations overall and by genotype group, with adjusted CLR and raw-abundance analyses for twelve taxa. |
| 11. Impact of genotypes on functional pathways | [`11_pathway_associations.R`](11_pathway_associations.R) | Filters MetaCyc pathways by prevalence and tests CLR- and RINT-transformed pathway abundance across genotype groups. Summarizes taxon-stratified contributions and model sensitivity to bacterial covariates. |
| 12. Intervention study | [`12_intervention.R`](12_intervention.R) | Estimates changes in bacterial abundance after the traditional Greenlandic and Western diets by SI genotype in the crossover study. Models use a baseline abundance offset and adjust for diet order and period. |
| 13. Cardiometabolic phenotypes and plasma protein markers | [`13_clinical_traits.R`](13_clinical_traits.R) | Tests RINT-transformed cardiometabolic traits and plasma proteins for reciprocal SI and LCT associations using a genetic relationship matrix. Includes survey-stratified SI protein analyses and comparison with UK Biobank estimates. |
| 14. Gastrointestinal health | [`14_gastrointestinal_health.R`](14_gastrointestinal_health.R) | Tests SI and LCT associations with gastrointestinal questionnaire outcomes, Bristol stool scores, and stool frequency, adjusting for age, sex, and two host-genotype PCs. |
| 15. Random forest | [`15_random_forest.R`](15_random_forest.R) | Evaluates genotype prediction from bacterial abundance and plasma proteins using out-of-bag and leave-one-out ROC curves. Compares bacterial panels with and without bifidobacteria. |
| 16. Variance partition using adjusted R² | [`16_variance_partition.01_food_groups.R`](16_variance_partition.01_food_groups.R) | Computes, for each species, the adjusted R² of each of the eight food groups and of Inuit ancestry: alone, after adjusting for ancestry (food groups) or diet (ancestry), and after also adjusting for urbanicity, BMI, age, *SI* genotype and sex (Fig. 6A). |
| 16. Variance partition using adjusted R² | [`16_variance_partition.02_diet_ancestry.R`](16_variance_partition.02_diet_ancestry.R) | Splits the community-level variance explained by diet and Inuit ancestry into a unique part for each and a shared part (Fig. 6B). |
| 16. Variance partition using adjusted R² | [`16_variance_partition.03_unique_shared.R`](16_variance_partition.03_unique_shared.R) | Partitions community-level variation among diet, Inuit ancestry, urbanicity, *SI* genotype, and sex, age and BMI into all 31 unique and shared fractions, and tests the unique fractions with 999 permutations. Run for species (Fig. 6C), MetaCyc pathways and weighted UniFrac (Fig. S10). |
| 16. Variance partition using adjusted R² | [`16_variance_partition.04_leave_one_out.R`](16_variance_partition.04_leave_one_out.R) | Refits the five-group partition leaving out one location other than Nuuk at a time and reports the range of each fraction. |
| 16. Variance partition using adjusted R² | [`16_variance_partition.05_combined.R`](16_variance_partition.05_combined.R) | Combines the species, pathway and UniFrac partitions into one figure and one table (Fig. S10). |
| 16. Single-food associations | [`16_variance_partition.06_food_single.R`](16_variance_partition.06_food_single.R) | Fits species-level models for 50 individual food variables with and without European ancestry adjustment. Produces the Fig. 6D panels showing significant association counts and boxplots of variance explained per species. |

## Figure scripts

| Figure | Script | Purpose |
| --- | --- | --- |
| Fig. 1A | [`figure1.01_sampling_map.R`](figure1.01_sampling_map.R) | Draws the map of the 17 sampling locations with the number of samples per location, marked by location type (capital, town, rural settlement). |
| Fig. 1B | [`figure1.02_host_pca.R`](figure1.02_host_pca.R) | Plots the first two principal components of the host genomes, coloured by Inuit ancestry proportion. |
| Fig. 1C | [`figure1.03_top_species.R`](figure1.03_top_species.R) | Plots the mean relative abundance of the 12 most abundant species as a stacked bar, beside violin plots of their relative abundance across participants. |
| Fig. 1D | [`figure1.04_pcoa_species.R`](figure1.04_pcoa_species.R) | Colours the weighted UniFrac PCoA by the relative abundance of *B. longum* (PCo1/PCo2) and *S. copri* (PCo3/PCo4), and computes the r² between each of the 12 most abundant species and PCo1–4. |
| Fig. 1E | [`figure1.05_species_urbanicity.R`](figure1.05_species_urbanicity.R) | Plots the mean relative abundance (± SEM) of the 12 most abundant species in the capital, towns and rural settlements. |
| Fig. 1F | [`figure1.06_diet_ancestry_urbanicity.R`](figure1.06_diet_ancestry_urbanicity.R) | Plots traditional diet (% energy) and Inuit ancestry by urbanicity, with the effects of town and settlement compared with the capital, adjusted for age and sex. |
| Fig. 3B | [`figure3.01_shannon.R`](figure3.01_shannon.R) | Plots Shannon diversity per genotype group, marking the samples from the intervention study. |
| Fig. 3C | [`figure3.02_beta_diversity.R`](figure3.02_beta_diversity.R) | Plots the weighted UniFrac PCoA of all samples coloured by genotype group, marking the samples from the intervention study, with 80% normal ellipses per group as a separate overlay. |
| Fig. 3D | [`figure3.03_circular_trees.R`](figure3.03_circular_trees.R) | Draws the SI and LCT circular taxonomic trees side by side with the same layout, coloured by signed FDR and sized by mean abundance, with the *Bifidobacterium* species connected across both trees; also a version labelling only *Bifidobacterium* with arcs naming key families. |
| Fig. S1B | [`figureS1.01_pcoa_all_species.R`](figureS1.01_pcoa_all_species.R) | Colours the weighted UniFrac PCoA (PCo1/PCo2 and PCo3/PCo4) by the relative abundance of each of the 12 most abundant species, with the r² of each axis. |

## Shared analysis functions

| Methods section | Script | Analysis purpose |
| --- | --- | --- |
| 7–12, 15–16. Phenotype and abundance transformations | [`utils/abundance_transforms.R`](utils/abundance_transforms.R) | Implements the CLR and rank-based inverse normal transformations used to construct analysis phenotypes. |
| 7–8, 13. Genetic association inputs | [`utils/gemma_inputs.R`](utils/gemma_inputs.R) | Aligns phenotypes and covariates to genotype sample order and writes association model inputs. |
| 7. Regional association visualization | [`utils/locuszoom_plot.R`](utils/locuszoom_plot.R) | Draws regional association plots with variant significance and gene annotations. |
| 8. Circular tree visualization | [`utils/lightning_base.R`](utils/lightning_base.R) | Builds circular taxonomic layouts and displays signed association results and taxon abundance. |
| 16. Variance partition using adjusted R² | [`utils/variance_partition.R`](utils/variance_partition.R) | Reads the variance partition inputs and computes adjusted R², all unique and shared fractions for any number of predictor groups by inclusion–exclusion, and permutation tests of the unique fractions. |
| 16. Variance partition using adjusted R² | [`data/variance_predictors.tsv`](data/variance_predictors.tsv), [`data/location_type.tsv`](data/location_type.tsv) | Assigns the 46 food items to the eight food groups, and the 17 sampling locations to urbanicity (Nuuk, town, rural settlement). |
| Fig. 1 | [`utils/figure1_common.R`](utils/figure1_common.R) | Holds the sampling locations (coordinates, location type, label positions), the 12 most abundant species and their colours, and the map and plot helpers for Figure 1. |
| Fig. 1D–F, S1B | [`utils/figure1_urbanicity.R`](utils/figure1_urbanicity.R) | Reads the inputs for Figure 1D–F and S1B, defines the urbanicity groups, and holds the PCoA, group-mean and plot-saving helpers. |
| Fig. 3B–C | [`utils/figure3_common.R`](utils/figure3_common.R) | Reads the diversity results and sample information, and holds the genotype-group colours, ellipse and plot-saving helpers. |
| 16. Single-food associations | [`utils/fit_variance_partition.R`](utils/fit_variance_partition.R) | Fits species-level models and summarizes coefficient estimates, adjusted significance, and variance explained by predictors. |

## Notability

All scripts were re-organized and formatted with support from GPT6.1 .
