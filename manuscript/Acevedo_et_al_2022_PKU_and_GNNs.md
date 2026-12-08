# Graph neuronal networks based on the genome-scale human metabolic network predict the phenotype of patients suffering from inborn errors of metabolism

## ABSTRACT

Phenylketonuria (PKU) is an inborn error of metabolism caused by mutations in the phenylalanine hydroxylase, resulting in increased levels of phenylalanine (Phe). The lack of treatment in PKU patients leads to severe intellectual disability, while starting treatment early in life can ameliorate such consequences. Neonatal screening is the primary diagnostic for PKU being based on the concentration of Phe in blood. The enzyme mutations associated with PKU generate diverse metabolic effects including unbalanced amino acid exchange in the blood–brain barrier (BBB), as well as lipid and carnitine metabolism disruption. Despite major advances in understanding the metabolic pathways involved in PKU, molecular mechanisms remain unclear. Graph neural networks (GNNs) allow the use of any given network such as a metabolic one to make predictions about its own behavior. We developed a GNN model based on the human metabolic network able to detect the PKU phenotype. The model correctly classified PKU patients with and without the concentration of Phe. We also performed an explainability analysis of the GNN model identifying clusters of enzymes and transporters that contribute the most to the classification task. These clusters showed several well known pathways involved in the physiopathology of PKU as well as others that recently have been suggested as critical for PKU. Thus GNNs demonstrated to be useful for dissecting the molecular mechanism giving rise to pathological phenotypes related to metabolic networks.

## INTRODUCTION

Phenylketonuria (PKU) is an inborn error of phenylalanine (Phe) metabolism caused by pathogenetic variants in the gene coding for the enzyme phenylalanine hydroxylase (PAH) which is responsible for converting Phe to tyrosine (Tyr). In PKU, PAH loses its activity and normal concentrations of Phe (35–120 μmol/l) are significantly exceeded. Clinically, untreated patients can develop severe intellectual disability and epilepsy, as well as behavioral, psychiatric, and movement problems. Neonatal screening is the primary diagnostic tool and allows treatment early in life, thus, ameliorating the adverse effects on neurocognitive function. Neonatal screening requires tandem mass spectrometry of amino acids, where diagnosis is done according to the values of Phe and Tyr. To date, treatment is based on dietary restriction of Phe; however, dietary guidelines can be challenging to adhere to. Moreover, some patients complying with dietary guidelines may not show desired outcomes. Other treatments are available which may overcome those drawbacks, including pharmacological ones, but so far, the efficiency rate is low. Hence, new approaches are being developed, such as mRNA and gene therapy.

Developing new drug- and genetic-based treatments for inborn errors of metabolism requires a clear and detailed understanding of the network of metabolic pathways involved in the disease. In the case of PKU, a network of pathways has not yet been fully described. To discover pathways involved in the physiopathology of a given metabolic disease it is necessary to account for the map of interactions between metabolites and enzymes or transporters, i.e., proteins. Usually, tandem mass spectrometry of metabolites is the only data available for PKU patients, thus lacking information about enzyme expression or activity. Moreover, metabolite coverage is narrow. This data scarcity prevents mapping interactions between metabolites and proteins, thus prompting the necessity for employing in-silico modeling approaches. Integrating measurements of metabolite levels along with maps of enzymes and transporters to make sense of phenotypes is highly challenging, mainly because phenotypes are defined by great diverse and intricate regulatory events.

The discovery of disease mechanisms and the development of new drugs require the study of not only molecules themselves but also their interactions. Given their complexity, metabolic networks are usually decomposed into metabolic pathways, i.e. series of chemical reactions related to perform a specific metabolic function. Graphs provide an intuitive representation of complex biological processes and facilitates understanding and modeling intricate molecular, cellular and biological processes (B. Zhang et al., 2014). The graph representation of metabolism consists of mapping each metabolite to a node and each reaction to a directed edge labeled with the enzyme acting as the catalyst (Jeong et al., 2000).

Deep learning allows us to detect complex patterns in the data, thus, representing an advantageous tool to perform bioinformatics, where the data represent interconnected and interdependent relationships between biological systems and their diverse components (Peng et al., 2021). In many cases, biological data is constructed as a biological network in non-Euclidean domains, such as the molecular structure of proteins and RNAs, genetic disease association networks, and protein interaction networks, which cannot be fully understood using linear traditional algorithms (X.-M. Zhang et al., 2021). Graph neural networks (GNNs) solve this problem, by following a recursive neighborhood message passing or aggregation scheme, where each node aggregates feature vectors of its neighbors to compute its new feature vector (Gilmer et al., 2017; Xu et al., 2018, p. 201). This model is able to take into account the scale, heterogeneity, and deep topological information of input data simultaneously. At present, GNNs show reliable performance in mining deep-level topological information, extracting the key features of data, and realizing the rapid processing of massive data (Duvenaud et al., 2015). In this work, we employed a deep learning-based approach to unveil potential networks conformed by enzymes and metabolites which may play critical roles in the physiopathology of PKU. we report that a GNN-based model that allows automated diagnosis of PKU using a classifier to discriminate between PKU or non-PKU patients based in their tandem mass spectrometry results and other inborn errors of metabolism-associated diseases and, furthermore, allows to interpret the metabolites that are more involved in the classification process, therefore, allowing us to separate the PKU from the non PKU patients. Noteworthy, from the analysis emerged enriched genes related with amino acid transport, phenylketonuria and phenylalanine hydroxylase. Next, we generated a model where Phe is masked to identify hidden metabolic pathways contributing to the development of PKU. Enriched genes are associated with transport, synthesis and degradation of lipids, and metabolism of acyl-carnitines metabolism which have been proposed as relevant components of the development of PKU. Unsupervised graph learning allowed us to identify not only the traditional metabolites and enzymes related with the disease, but also, other metabolites, including some that have been proposed as relevant for the development of the disease. Together, these results underpin the potential of GNN to perform automatic diagnosis of inborn error of metabolism and, furthermore, to identify metabolic pathways involved in the disease, which is fundamental to the development of therapeutic strategies. Overall, this approach gives us a broad vision of how the signaling is at the moment of the diagnosis. In this case, the graph neural network corresponds to the metabolic network, therefore, making it easier and intuitive to pinpoint the pathways that are involved in the disease. This represents an advantage given that we can directly use the biological network.

## RESULTS

### Graphs embeddings space separates PKU patients and explainer-derived weights showed key edges

We used a genome-scale reconstruction of human metabolism as our graph and the GNN architecture known as Graph Isomorphism Network (GIN) for generating node embeddings. The graph isomorphism problem asks whether two graphs are topologically identical. Node embeddings learned by GIN are used for graph classification following a “readout” function that, given embeddings of individual nodes, produces the embedding of the entire graph (Xu et al., 2019). Along with the human metabolic network (Brunk et al., 2018), our metabolic-GIN model used tandem mass spectrometry metabolite measurements from PKU and healthy patients as metabolite features. For features related to reactions (enzymes and transporters), i.e. flux, we calculated the attainable flux distributions. Thus nodes features comprised metabolite abundance and flux. Then each patient was associated with a unique graph that had its metabolite levels and a random sample of flux for each reaction. Figure 1a shows a naive attempt of distinguishing PKU from controls without the use of the GIN and the metabolic model. Here, it can be seen that patients are not well separated. Figure 1b shows the graph embeddings generated by the metabolic-GIN model where it can be seen that the embedding space separated PKU from control patients. Next, in order to force the model to learn from nodes not directly linked to Phe, we hide the value of the Phe and retrain the metabolic-GIN model. The graphs embedding of this last model is shown in Figure 1c, here, it can be seen the embedding space formed more clusters but still was able to separate PKU from control patients. Since we aim at finding characteristic pathways of the PKU phenotype, we determined the edges having the highest contribution to the correct classification of the patients. Figure 1d shows the explainer results for the model trained passing the Phe values, a few edges had the highest weights while several subgraph components were formed upon these edges, from these it can be observed that one major component concentrated several edges. Figure 1e shows the weights for the model trained with the values for Phe masked. Here, it can be observed that also few edges had high weights, but the subgraphs show several components with highly connected nodes.

The next step was to mask the Phe and perform a new analysis, where the model was not able to “see” Phe concentrations, thus, it does not consider the contribution of Phe to the classification of the patients. Considering these parameters, the model is able to classify PKU from non-PKU subjects with a X % of efficiency.

![Figure 1](figures/figure_1.png)

**Figure 1. Metabolite concentrations from patients, metabolic network reconstruction, and flux samples. (a):** Plasma amino acids from the control group. **(b):** Plasma acyl-carnitines from the control group. **(c):** Plasma amino acids from the PKU group. **(d):** Plasma acyl-carnitines from the PKU group. Low-dimensional representation of the unbalanced **(e)** and balanced (augmented) dataset **(f)**. **(g):** Human metabolic network showing the amino acids (green), and acyl-carnitines (orange) for which plasma concentration were measured. **(h):** Flux samples from phenylalanine and tetrahydrobiopterin metabolic subsystems.

![Figure 2](figures/figure_2.png)

**Figure 2. Graph Neural Network (GNN) evaluation as a binary classifier and explainability analysis.** The GNN was trained either considering Phe concentrations and masking them. **(a):** ROC curve and AUC from the GNN trained with Phe concentrations. **(b)**: Edge scores over the 99th percentile, the top-left inset shows the subgraph comprising the edges. **(c):** ROC curve and AUC from the GNN trained without Phe concentrations. **(d)**: Edge scores over the 99th percentile, the top-left inset shows the subgraph comprising the edges.

### Graph explainability and functional analysis of the non-masked GNN

The edge explainability weights from the masked GNN showed that PKU and control patients clearly clustered together (Figure 3a). Also, patterns between edge weights were found and clustered together. Enzyme-related genes showed enriched KEGG pathways related with metabolism, degradation and biosynthesis of fatty acids (Figure 4b). In the disease genetic network appear a couple of proteinemias and some brain-related diseases (Figure 4c). Regarding transport genes, enriched KEGG pathways mainly consist of synaptic process, while disease genetic network protein and amino acids dysfunctions (Figure 4d).

The heatmap depicted in Figure 3a represents the non supervised hierarchical clusterization using as input data the metabolic network, represented as a graph, associated with each patient. The applied method for this analysis is unsupervised, thus, no labels associated with the phenotype of the patients are given to the model to perform the analysis. Noteworthy, from the model naturally emerged two distinct classes of patients: PKU and non-PKU, underpinning the classification power of our model. The heatmap is composed of columns, representing the enzymes or edges, and rows, representing the patients. Each point of the heatmap represents the weight of a particular edge associated for a particular patient. In the upper part of the heatmap is the score of each edge, which is the sum of the weights for a particular edge for all the patients included in the study. The score allows the model to identify 4 clusters of edges: C1, C2 and C4 emerge as high-contributing clusters and C3 as low-contributing edge cluster. Each edge represents an enzyme and thus also an associated gene. The next step was to analyze the enzymes which contribute the most to the classification of the patients, we performed three enrichment analysis: Gene onthology (GO), KEGG pathways and Disease genetic network. For the GO analysis, enriched biological processes include transport of macromolecules across the plasma membrane, including terminus amino acid transport, carboxylic acid transport (Figure 2b). KEGG analysis exhibits enrichment of protein digestion and absorption and also emerges phenylalanine metabolism, including phenylalanine hydroxylase (PAH). For the disease genetic network, enriched terms include aminoacid metabolism, inborn errors and also phenylketonurias. Here, another terms such as lysinuric protein intolerance, cystinuria and hartnup disease also emerge as highly contributing genes

![Figure 3](figures/figure_3.png)

**Figure 3. Edge clustering and functional analysis based on explainability weights from the non-masked graph neural network. (a):** Heatmap representing the two-way unsupervised hierarchical clusterization of edge weights for each patient; *top*: Total Score (TS) is shown for each edge; *bottom*: each of the edge clusters is annotated as C1, C2, C3 and C4; *left*: rows are color-annotated according to the group from which each patient belongs. **(b):** KEGG enriched pathways in the edges associated with enzymes. **(c):** DisGeNET enriched diseases in the edges associated with enzymes. **(d):** KEGG enriched pathways in the edges associated with transporters. **(e):** DisGeNET enriched diseases in the edges associated with transporters.

### Graph explainability and functional analysis of the masked GNN

The edge explainability weights from the masked GNN showed that PKU and control patients roughly clusterized together (Figure 4a). Also, patterns between edge weights were found and clustered together. Enzyme-related genes showed enriched KEGG pathways related with metabolism, degradation and biosynthesis of fatty acids (Figure 4b). In the disease genetic network appear a couple of proteinemias and some brain-related diseases (Figure 4c). Regarding transport genes, enriched KEGG pathways mainly consist of synaptic process, while disease genetic network protein and amino acids dysfunctions (Figure 4d).


![Figure 4](figures/figure_4.png)

**Figure 4. Edge clustering and functional analysis based on explainability weights from the masked graph neural network. (a):** Heatmap representing the two-way unsupervised hierarchical clusterization of edge weights for each patient; *top*: Total Score (TS) is shown for each edge; *bottom*: each of the edge clusters is annotated as C1, C2, C3 and C4; *left*: rows are color-annotated according to the group from which each patient belongs. **(b):** KEGG enriched pathways in the edges associated with enzymes. **(c):** DisGeNET enriched diseases in the edges associated with enzymes. **(d):** KEGG enriched pathways in the edges associated with transporters. **(e):** DisGeNET enriched diseases in the edges associated with transporters.

## CONCLUSION

The study of biological networks greatly contributes to bioinformatics studies, especially for revealing the complex mechanisms of diseases. Network-based disease prediction methods had been proposed in 2011 (Barabasi et al., 2011), which was based on the assumption that “if a few disease components are identified, other disease-related components are likely to be found in their network-based vicinity.” To date, much has been done regarding the application of networks to disease research, nonetheless, integration between metabolic networks and GNNs has remained unexplored. Our results showed in the first place that metabolic reconstructions are suitable to be used as graphs for GNN learning. Moreover, flux sampling proved its usefulness as a strategy to fill great portions of the graph which have no features. Regarding learning tasks, we used a GIN architecture which effectively deals with isomorphism problems in graphs. GIN showed outstanding performance, graph embeddings separated PKU and control patients in roughly well defined subspaces, even when Phe was taken out from the feature data.

## METHODS

*Metabolic network reconstruction.* The metabolic network corresponded to a thermodynamically curated model of human metabolism. This model is available at <https://github.com/EPFL-LCSB/redhuman/tree/master/models>

*Graph neural network.* The Graph Isomorphism Network (GIN) was employed for generating node embeddings. The graph isomorphism problem asks whether two graphs are topologically identical. Node embeddings learned by GIN are used for graph classification following a “readout” function that, given embeddings of individual nodes, produces the embedding of the entire graph (Xu et al., 2019). GNN models are used to analyze graph-structured data. In this work, human metabolism of each patient corresponds to a graph, thus, resulting in X number of graphs in total. In this graph, i.e. including amino acids, acyl-carnitines, are represented by a node and the interaction with an enzyme or protein is represented by an edge.

*Software.* Manipulation of the metabolic network and its corresponding graph was done via COBRApy and NetworkX. All GIN-related tasks including graph data manipulation and learning-related routines were carried out by using Geometric Pytorch.

*Code availability.* For reproducibility, all results may be replicated by running the code available at <https://github.com/DeepenData/geometric_cobra>.

## Graph classification task references:

1.  Constructing a knowledge-based heterogeneous information graph for medical health status classification. Thuan Pham\* , Xiaohui Tao, Ji Zhang and Jianming Yong

In this study, they build a classification model for diagnosis that combines a **heterogeneous graph classification model (HIG model)** by using both semantic similarity and Pearson correlation with another model. They integrated **knowledge of the medical domain extracted from titles and abstracts of MEDLINE** to discover how to assess the links between objects relating to medical concepts. A knowledge-base HIG model then was developed for the prediction of a patient’s health status. It achieved: a) Notable performance in improving the accuracy of predicting the status of health risks, b) Helps practitioners become more confident in making final decisions in diagnosing illness and c) Biomedical literature could assist in building a classification model (Pham et al., 2020).

2.  Developing a Graph Convolution-Based Analysis Pipeline for Multi-Modal Neuroimage Data: An Application to Parkinson’s Disease . Christian McDaniel , Shannon Quinn

Parkinson’s disease (PD) is a highly prevalent neurodegenerative condition. Neuroimage data from magnetic resonance imaging (MRI) is an attractive research tool, but developing sound analytical techniques for this data has proven difficult. Mainly, multiple image modalities are needed to compile the most accurate view possible; the process of incorporating multiple image modalities into a single holistic model is both poorly defined and extremely challenging. They developed a **novel graph-based convolutional neural network (GCN) architecture** that allows the preprocessing, formatting, and analyzing **multimodal neuroimage data.** They tested their model on data downloaded from the Parkinson’s Progression Markers Initiative (PPMI) database and it uniquely allows for direct interpretation of its results (McDaniel & Quinn, 2019).

3.  Graph Classification using Structural Attention. John Boaz Lee

Esto es parte del abstract del paper:

In many real-world applications, however, graphs can be noisy with discriminative patterns confined to certain regions in the graph only. In this work, we study the problem of **attention-based graph classification.** The use of attention **allows us to focus on small but informative parts** of the graph, avoiding noise in the rest of the graph. We present a novel RNN model, called the Graph Attention Model (GAM), that processes only a portion of the graph by **adaptively selecting a sequence of “informative” nodes**. **Experimental results on multiple real-world datasets** show that the proposed method is competitive against various well-known methods in graph classification even though our method is limited to only a portion of the graph (Lee et al., 2018) .

We evaluated our proposed method on the binary classification task using **five real-world graph datasets: HIV, NCI1, NCI-33, NCI-83, and NCI-123** (Kong et al., 2011**).** These datasets have been made publicly available by the National Cancer Institute (NCI)1 \[34\].

Dual Active Feature and Sample Selection for Graph Classification, Kong 2011

Faltan citas de aquí en adelante….

4.  InfoGraph: Unsupervised and Semi-supervised Graph-Level Representation Learning via Mutual Information Maximization. Fan-Yun Sun, Jordan Hoffmann, Vikas Verma, Jian Tang

This paper studies learning the **representations of whole graphs in both unsupervised and semi-supervised scenarios**. Graph-level representations are critical in a variety of real-world applications such as predicting the properties of molecules and community analysis in social networks. Traditional graph kernel based methods are simple, yet effective for obtaining fixed-length representations for graphs but **they suffer from poor generalization due to hand-crafted designs**. There are also some recent methods based on language models (e.g. graph2vec) but they tend to only consider certain substructures (e.g. subtrees) as graph representatives. Inspired by recent progress of unsupervised representation learning, in this paper we proposed a novel method called **InfoGraph for learning graph-level representations.** We **maximize the mutual information between the graph-level representation and the representations of substructures of different scales** (e.g., nodes, edges, triangles). By doing so, the graph-level representations encode aspects of the data that are shared across different scales of substructures. Furthermore, we further propose InfoGraph\*, an extension of InfoGraph for semi-supervised scenarios. InfoGraph\* maximizes the mutual information between unsupervised graph representations learned by InfoGraph and the representations learned by existing supervised methods. As a result, the supervised encoder learns from unlabeled data while preserving the latent semantic space favored by the current supervised task. Experimental results on the tasks of graph classification and molecular property prediction show that InfoGraph is superior to state-of-the-art baselines and InfoGraph\* can achieve performance competitive with state-of-the-art semi-supervised models.

For graph classification, we conduct experiments on **6 well-known benchmark datasets: MUTAG, PTC, REDDIT-BINARY, REDDIT-MULTI-5K, IMDB-BINARY, and IMDB-MULTI (Yanardag & Vishwanathan (2015)).** For semi-supervised learning tasks, we use the publicly available QM9 dataset Ramakrishnan et al. (2014). Additional details of the datasets can be found in Appendix B.

REVISAR!!! For graph classification tasks, we adopt the same procedure of previous works Niepert et al. (2016); Verma & Zhang (2017); Yanardag & Vishwanathan (2015); Zhang et al. (2018) to make a fair comparison and used 10-fold cross validation accuracy to report the classification performance.

5.  Pooling Regularized Graph Neural Network for fMRI Biomarker Analysis

Xiaoxiao Li, Yuan Zhou, Nicha C. Dvornek, Muhan Zhang, Juntang Zhuang, Pamela Ventola, James S Duncan

Understanding how certain brain regions relate to a specific neurological disorder has been an important area of neuroimaging research. A promising approach to identify the salient regions is using Graph Neural Networks (GNNs), which can be used to analyze **graph structured data, e.g. brain networks constructed by functional magnetic resonance imaging (fMRI).** We propose an interpretable GNN framework with a novel salient region selection mechanism to determine neurological brain biomarkers associated with disorders. Specifically, **we design novel regularized pooling layers that highlight salient regions of interests (ROIs) so that we can infer which ROIs are important to identify a certain disease** based on the node pooling scores calculated by the pooling layers. Our proposed framework, **Pooling Regularized-GNN (PR-GNN)**, encourages reasonable ROI-selection and provides flexibility to preserve either individual- or group-level patterns. We **apply the PR-GNN framework on a Biopoint Autism Spectral Disorder (ASD) fMRI dataset.** We investigate different choices of the hyperparameters and show that PR-GNN outperforms baseline methods in terms of classification accuracy. The salient ROI detection results show high correspondence with the previous neuroimaging-derived biomarkers for ASD.

6.  HeteroMed: Heterogeneous Information Network for Medical Diagnosis

Anahita Hosseini 2018

With the recent availability of Electronic Health Records (EHR) and great opportunities they offer for advancing medical informatics, there has been growing interest in mining EHR for improving quality of care. Disease diagnosis due to its sensitive nature, huge costs of error, and complexity has become an increasingly important focus of research in past years. Existing studies model EHR by capturing co-occurrence of clinical events to learn their latent embeddings. However, relations among clinical events carry various semantics and contribute differently to disease diagnosis which gives precedence to a more advanced modeling of heterogeneous data types and relations in EHR data than existing solutions. To address these issues, we represent how high-dimensional EHR data and its rich relationships can be suitably translated into HeteroMed, a heterogeneous information network for robust medical diagnosis. Our modeling approach allows for straightforward handling of missing values and heterogeneity of data. HeteroMed exploits metapaths to capture higher level and semantically important relations contributing to disease diagnosis. Furthermore, it employs a joint embedding framework to tailor clinical event representations to the disease diagnosis goal. To the best of our knowledge, this is the first study to use Heterogeneous Information Network for modeling clinical data and disease diagnosis. Experimental results of our study show superior performance of HeteroMed compared to prior methods in prediction of exact diagnosis codes and general disease cohorts. Moreover, HeteroMed outperforms baseline models in capturing similarities of clinical events which are examined qualitatively through case studies.

## REFERENCES

Brunk, E., Sahoo, S., Zielinski, D. C., Altunkaya, A., Dräger, A., Mih, N., Gatto, F., Nilsson, A., Preciat Gonzalez, G. A., Aurich, M. K., Prlić, A., Sastry, A., Danielsdottir, A. D., Heinken, A., Noronha, A., Rose, P. W., Burley, S. K., Fleming, R. M. T., Nielsen, J., … Palsson, B. O. (2018). Recon3D enables a three-dimensional view of gene variation in human metabolism. *Nature Biotechnology*, *36*(3), 272–281. https://doi.org/10.1038/nbt.4072

Duvenaud, D., Maclaurin, D., Aguilera-Iparraguirre, J., Gómez-Bombarelli, R., Hirzel, T., Aspuru-Guzik, A., & Adams, R. P. (2015). *Convolutional Networks on Graphs for Learning Molecular Fingerprints* (arXiv:1509.09292). arXiv. http://arxiv.org/abs/1509.09292

Gilmer, J., Schoenholz, S. S., Riley, P. F., Vinyals, O., & Dahl, G. E. (2017). *Neural Message Passing for Quantum Chemistry* (arXiv:1704.01212). arXiv. http://arxiv.org/abs/1704.01212

Jeong, H., Tombor, B., Albert, R., & Oltvai, Z. N. (2000). *The large-scale organization of metabolic networks*. *407*, 4.

Kong, X., Fan, W., & Yu, P. S. (2011). Dual active feature and sample selection for graph classification. *Proceedings of the 17th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining - KDD ’11*, 654. https://doi.org/10.1145/2020408.2020511

Lee, J. B., Rossi, R., & Kong, X. (2018). Graph Classification using Structural Attention. *Proceedings of the 24th ACM SIGKDD International Conference on Knowledge Discovery & Data Mining*, 1666–1674. https://doi.org/10.1145/3219819.3219980

McDaniel, C., & Quinn, S. (2019). *Developing a Graph Convolution-Based Analysis Pipeline for Multi-Modal Neuroimage Data: An Application to Parkinson’s Disease*. 42–49. https://doi.org/10.25080/Majora-7ddc1dd1-006

Peng, G. C. Y., Alber, M., Buganza Tepole, A., Cannon, W. R., De, S., Dura-Bernal, S., Garikipati, K., Karniadakis, G., Lytton, W. W., Perdikaris, P., Petzold, L., & Kuhl, E. (2021). Multiscale Modeling Meets Machine Learning: What Can We Learn? *Archives of Computational Methods in Engineering*, *28*(3), 1017–1037. https://doi.org/10.1007/s11831-020-09405-5

Pham, T., Tao, X., Zhang, J., & Yong, J. (2020). Constructing a knowledge-based heterogeneous information graph for medical health status classification. *Health Information Science and Systems*, *8*(1), 10. https://doi.org/10.1007/s13755-020-0100-6

Xu, K., Hu, W., Leskovec, J., & Jegelka, S. (2019). *How Powerful are Graph Neural Networks?* (arXiv:1810.00826). arXiv. http://arxiv.org/abs/1810.00826

Xu, K., Li, C., Tian, Y., Sonobe, T., Kawarabayashi, K., & Jegelka, S. (2018). *Representation Learning on Graphs with Jumping Knowledge Networks* (arXiv:1806.03536). arXiv. http://arxiv.org/abs/1806.03536

Zhang, B., Tian, Y., & Zhang, Z. (2014). Network Biology in Medicine and Beyond. *Circulation: Cardiovascular Genetics*, *7*(4), 536–547. https://doi.org/10.1161/CIRCGENETICS.113.000123

Zhang, X.-M., Liang, L., Liu, L., & Tang, M.-J. (2021). Graph Neural Networks and Their Current Applications in Bioinformatics. *Frontiers in Genetics*, *12*, 690049. https://doi.org/10.3389/fgene.2021.690049

## Supplemetary tables

*The supplementary tables are images in the .docx; they are transcribed below as text. Each table links to its original image.*

**S-Table 1. Reaction-associated genes (Cluster 1).** *(Masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| ALB | 213 | albumin |
| APOA1 | 335 | apolipoprotein A1 |
| APOB | 338 | apolipoprotein B |
| APOC1 | 341 | apolipoprotein C1 |
| APOC2 | 344 | apolipoprotein C2 |
| APOC3 | 345 | apolipoprotein C3 |
| APOE | 348 | apolipoprotein E |
| F2 | 2147 | coagulation factor II, thrombin |
| FGA | 2243 | fibrinogen alpha chain |
| GYG1 | 2992 | glycogenin 1 |
| GYG2 | 8908 | glycogenin 2 |
| NDUFAB1 | 4706 | NADH:ubiquinone oxidoreductase subunit AB1 |
| PLG | 5340 | plasminogen |
| SERPINA1 | 5265 | serpin family A member 1 |
| SERPINA3 | 12 | serpin family A member 3 |
| SHMT1 | 6470 | serine hydroxymethyltransferase 1 |
| TFRC | 7037 | transferrin receptor |
| TXN | 7295 | thioredoxin |
| TXN2 | 25828 | thioredoxin 2 |

[Original image](figures/supplementary/supp_table_01_masked.png)

**S-Table 2. Reaction-associated genes (Cluster 2).** *(Masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
|  | 883 | kynurenine aminotransferase 1 |
| ALB | 213 | albumin |
| APOA1 | 335 | apolipoprotein A1 |
| APOB | 338 | apolipoprotein B |
| APOC1 | 341 | apolipoprotein C1 |
| APOC2 | 344 | apolipoprotein C2 |
| APOC3 | 345 | apolipoprotein C3 |
| APOE | 348 | apolipoprotein E |
| BCAT1 | 586 | branched chain amino acid transaminase 1 |
| F2 | 2147 | coagulation factor II, thrombin |
| FGA | 2243 | fibrinogen alpha chain |
| GYG1 | 2992 | glycogenin 1 |
| GYG2 | 8908 | glycogenin 2 |
| KYAT1 | 883 | kynurenine aminotransferase 1 |
| NDUFAB1 | 4706 | NADH:ubiquinone oxidoreductase subunit AB1 |
| PLG | 5340 | plasminogen |
| SERPINA1 | 5265 | serpin family A member 1 |
| SERPINA3 | 12 | serpin family A member 3 |
| TFRC | 7037 | transferrin receptor |
| TXN | 7295 | thioredoxin |
| TXN2 | 25828 | thioredoxin 2 |

[Original image](figures/supplementary/supp_table_02_masked.png)

**S-Table 3. Reaction-associated genes (Cluster 3).** *(Masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| ALB | 213 | albumin |
| APOB | 338 | apolipoprotein B |
| APOC1 | 341 | apolipoprotein C1 |
| APOC2 | 344 | apolipoprotein C2 |
| APOE | 348 | apolipoprotein E |
| F2 | 2147 | coagulation factor II, thrombin |
| FGA | 2243 | fibrinogen alpha chain |
| GYG1 | 2992 | glycogenin 1 |
| GYG2 | 8908 | glycogenin 2 |
| NDUFAB1 | 4706 | NADH:ubiquinone oxidoreductase subunit AB1 |
| PLG | 5340 | plasminogen |
| SERPINA1 | 5265 | serpin family A member 1 |
| SERPINA3 | 12 | serpin family A member 3 |
| TFRC | 7037 | transferrin receptor |
| TXN2 | 25828 | thioredoxin 2 |

[Original image](figures/supplementary/supp_table_03_masked.png)

**S-Table 4. Transport-associated genes (Cluster 1).** *(Masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| SLC6A5 | 9152 | solute carrier family 6 member 5 |
| SLC6A9 | 6536 | solute carrier family 6 member 9 |

[Original image](figures/supplementary/supp_table_04_masked.png)

**S-Table 5. Transport-associated genes (Cluster 2).** *(Masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| SLC36A1 | 206358 | solute carrier family 36 member 1 |
| SLC36A2 | 153201 | solute carrier family 36 member 2 |
| SLC3A2 | 6520 | solute carrier family 3 member 2 |
| SLC6A7 | 6534 | solute carrier family 6 member 7 |
| SLC7A10 | 56301 | solute carrier family 7 member 10 |
| SLC7A5 | 8140 | solute carrier family 7 member 5 |

[Original image](figures/supplementary/supp_table_05_masked.png)

**S-Table 1. Reaction-associated genes (Cluster 1).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| ACE2 | 59272 | angiotensin converting enzyme 2 |
| ALB | 213 | albumin |
| APOA1 | 335 | apolipoprotein A1 |
| APOB | 338 | apolipoprotein B |
| APOC1 | 341 | apolipoprotein C1 |
| APOC2 | 344 | apolipoprotein C2 |
| APOC3 | 345 | apolipoprotein C3 |
| APOE | 348 | apolipoprotein E |
| CLTRN | 57393 | collectrin, amino acid transport regulator |
| DDC | 1644 | dopa decarboxylase |
| F2 | 2147 | coagulation factor II, thrombin |
| FGA | 2243 | fibrinogen alpha chain |
| GOT1 | 2805 | glutamic-oxaloacetic transaminase 1 |
| GYG1 | 2992 | glycogenin 1 |
| GYG2 | 8908 | glycogenin 2 |
| NDUFAB1 | 4706 | NADH:ubiquinone oxidoreductase subunit AB1 |
| PAH | 5053 | phenylalanine hydroxylase |
| PLG | 5340 | plasminogen |
| SERPINA1 | 5265 | serpin family A member 1 |
| SERPINA3 | 12 | serpin family A member 3 |
| TFRC | 7037 | transferrin receptor |
| TXN | 7295 | thioredoxin |
| TXN2 | 25828 | thioredoxin 2 |

[Original image](figures/supplementary/supp_table_06_non_masked.png)

**S-Table 2. Reaction-associated genes (Cluster 2).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| ACE2 | 59272 | angiotensin converting enzyme 2 |
| CLTRN | 57393 | collectrin, amino acid transport regulator |
| CMA1 | 1215 | chymase 1 |

[Original image](figures/supplementary/supp_table_07_non_masked.png)

**S-Table 3. Reaction-associated genes (Cluster 3).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| ACE2 | 59272 | angiotensin converting enzyme 2 |
| CLTRN | 57393 | collectrin, amino acid transport regulator |
| CMA1 | 1215 | chymase 1 |
| CPA1 | 1357 | carboxypeptidase A1 |
| CPA2 | 1358 | carboxypeptidase A2 |
| CPA5 | 93979 | carboxypeptidase A5 |
| CPA6 | 57094 | carboxypeptidase A6 |
| TPSAB1 | 7177 | tryptase alpha/beta 1 |
| TPSB2 | 64499 | tryptase beta 2 |
| TPSD1 | 23430 | tryptase delta 1 |

[Original image](figures/supplementary/supp_table_08_non_masked.png)

**S-Table 4. Transport-associated genes (Cluster 1).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| SLC38A1 | 81539 | solute carrier family 38 member 1 |
| SLC38A3 | 10991 | solute carrier family 38 member 3 |
| SLC38A4 | 55089 | solute carrier family 38 member 4 |
| SLC38A5 | 92745 | solute carrier family 38 member 5 |
| SLC3A1 | 6519 | solute carrier family 3 member 1 |
| SLC3A2 | 6520 | solute carrier family 3 member 2 |
| SLC43A1 | 8501 | solute carrier family 43 member 1 |
| SLC43A2 | 124935 | solute carrier family 43 member 2 |
| SLC6A14 | 11254 | solute carrier family 6 member 14 |
| SLC6A19 | 340024 | solute carrier family 6 member 19 |
| SLC7A1 | 6541 | solute carrier family 7 member 1 |
| SLC7A2 | 6542 | solute carrier family 7 member 2 |
| SLC7A3 | 84889 | solute carrier family 7 member 3 |
| SLC7A5 | 8140 | solute carrier family 7 member 5 |
| SLC7A6 | 9057 | solute carrier family 7 member 6 |
| SLC7A7 | 9056 | solute carrier family 7 member 7 |
| SLC7A8 | 23428 | solute carrier family 7 member 8 |
| SLC7A9 | 11136 | solute carrier family 7 member 9 |

[Original image](figures/supplementary/supp_table_09_non_masked.png)

**S-Table 5. Transport-associated genes (Cluster 2).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| SLC16A10 | 117247 | solute carrier family 16 member 10 |
| SLC38A1 | 81539 | solute carrier family 38 member 1 |
| SLC38A2 | 54407 | solute carrier family 38 member 2 |
| SLC38A4 | 55089 | solute carrier family 38 member 4 |
| SLC3A2 | 6520 | solute carrier family 3 member 2 |
| SLC43A1 | 8501 | solute carrier family 43 member 1 |
| SLC43A2 | 124935 | solute carrier family 43 member 2 |
| SLC6A14 | 11254 | solute carrier family 6 member 14 |
| SLC6A19 | 340024 | solute carrier family 6 member 19 |
| SLC7A1 | 6541 | solute carrier family 7 member 1 |
| SLC7A2 | 6542 | solute carrier family 7 member 2 |
| SLC7A3 | 84889 | solute carrier family 7 member 3 |
| SLC7A5 | 8140 | solute carrier family 7 member 5 |
| SLC7A6 | 9057 | solute carrier family 7 member 6 |
| SLC7A7 | 9056 | solute carrier family 7 member 7 |
| SLC7A8 | 23428 | solute carrier family 7 member 8 |
| SLC7A9 | 11136 | solute carrier family 7 member 9 |

[Original image](figures/supplementary/supp_table_10_non_masked.png)

**S-Table 5. Transport-associated genes (Cluster 3).** *(Non-masked model)*

| Symbol | Entrez ID | Description |
|---|---|---|
| SLC3A2 | 6520 | solute carrier family 3 member 2 |
| SLC43A1 | 8501 | solute carrier family 43 member 1 |
| SLC43A2 | 124935 | solute carrier family 43 member 2 |
| SLC6A14 | 11254 | solute carrier family 6 member 14 |
| SLC6A19 | 340024 | solute carrier family 6 member 19 |
| SLC7A5 | 8140 | solute carrier family 7 member 5 |
| SLC7A6 | 9057 | solute carrier family 7 member 6 |
| SLC7A8 | 23428 | solute carrier family 7 member 8 |
| SLC7A9 | 11136 | solute carrier family 7 member 9 |

[Original image](figures/supplementary/supp_table_11_non_masked.png)
