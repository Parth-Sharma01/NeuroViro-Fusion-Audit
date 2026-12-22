import os
import re

MS_PATH = r"C:\Users\parth\ResearchPaper\NeuroViro-Fusion-Audit\manuscript\manuscript_final.md"

# Map ref number 1..50 -> (in-text cite, full APA entry, sort_key)
REFS = {
    1: ("Katsoulaki et al., 2025", "Katsoulaki, E., Dimopoulos, D., & Hadjipavlou-Litina, D. (2025). Multitarget Compounds Designed for Alzheimer, Parkinson, and Huntington Neurodegeneration Diseases. *Pharmaceuticals*, 18, 831. https://doi.org/10.3390/ph18060831"),
    2: ("Ghanem, 2018", "Ghanem, D. (2018). Clinical Pathogenicis of Alzheimer and Parkinson. *Psychology and Mental Health Care*, 2, 01-01. https://doi.org/10.31579/2637-8892/020"),
    3: ("Zempel & Mandelkow, 2015", "Zempel, H., & Mandelkow, E. (2015). Tau missorting and spastin-induced microtubule disruption in neurodegeneration: Alzheimer Disease and Hereditary Spastic Paraplegia. *Molecular Neurodegeneration*, 10. https://doi.org/10.1186/s13024-015-0064-1"),
    4: ("Walter & van Echten-Deckert, 2013", "Walter, J., & van Echten-Deckert, G. (2013). Cross-talk of membrane lipids and Alzheimer-related proteins. *Molecular Neurodegeneration*, 8, 34. https://doi.org/10.1186/1750-1326-8-34"),
    5: ("Lin et al., 1996", "Lin, W., Shang, D., & Itzhaki, R. F. (1996). Neurotropic viruses and Alzheimer disease. *Molecular and Chemical Neuropathology*, 28, 135-141. https://doi.org/10.1007/bf02815215"),
    6: ("Wang & Tian, 2012", "Wang, J., & Tian, Q. (2012). Molecular Mechanisms Underlie Alzheimer-like Tau Hyperphosphorylation and Neurodegeneration. *Progress in Biochemistry and Biophysics*, 39, 771-777. https://doi.org/10.3724/sp.j.1206.2012.00333"),
    7: ("Bartsch et al., 2023", "Bartsch, T., Berg, D., Heneka, M., et al. (2023). Parkinson- und Alzheimer-Erkrankung als Systemerkrankungen. *Der Nervenarzt*, 94, 875-884. https://doi.org/10.1007/s00115-023-01542-z"),
    8: ("Ramanan & Day, 2023", "Ramanan, V. K., & Day, G. S. (2023). Anti-amyloid therapies for Alzheimer disease: finally, good news for patients. *Molecular Neurodegeneration*, 18. https://doi.org/10.1186/s13024-023-00637-0"),
    9: ("Banks, 2023", "Banks, W. A. (2023). SARS-CoV-2, the blood-brain barrier, and neuroinflammation. *Journal of Affective Disorders Reports*, 12, 100519. https://doi.org/10.1016/j.jadr.2023.100519"),
    10: ("Yang et al., 2026", "Yang, R., Huang, K., Zhang, H., et al. (2026). Correction: SARS-CoV-2 productively infects human brain microvascular endothelial cells. *Journal of Neuroinflammation*, 23. https://doi.org/10.1186/s12974-026-04153-y"),
    11: ("De Vlieger et al., 2026", "De Vlieger, L., Van Wonterghem, E., Van Imschoot, G., et al. (2026). Recurrent mild SARS-CoV-2 infection affects the lung-brain axis in wild type and Alzheimer's mice. *Journal of Neuroinflammation*. https://doi.org/10.1186/s12974-026-04072-y"),
    12: ("Su et al., 2026", "Su, W., Ju, J., Gu, M., et al. (2026). Correction: SARS-CoV-2 envelope protein triggers depression-like behaviors and dysosmia via TLR2-mediated neuroinflammation in mice. *Journal of Neuroinflammation*, 23. https://doi.org/10.1186/s12974-026-04097-3"),
    13: ("Boyd et al., 2022", "Boyd, R. J., Avramopoulos, D., Jantzie, L. L., et al. (2022). Neuroinflammation represents a common theme amongst genetic and environmental risk factors for Alzheimer and Parkinson diseases. *Journal of Neuroinflammation*, 19. https://doi.org/10.1186/s12974-022-02584-x"),
    14: ("Proust et al., 2023", "Proust, A., Queval, C. J., Harvey, R., et al. (2023). Differential effects of SARS-CoV-2 variants on central nervous system cells and blood-brain barrier functions. *Journal of Neuroinflammation*, 20. https://doi.org/10.1186/s12974-023-02861-3"),
    15: ("Frew et al., 2020", "Frew, J., Baradaran-Heravi, A., Balgi, A. D., et al. (2020). Premature termination codon readthrough upregulates progranulin expression and improves lysosomal function in preclinical models of GRN deficiency. *Molecular Neurodegeneration*, 15. https://doi.org/10.1186/s13024-020-00369-5"),
    16: ("van Swieten & Heutink, 2008", "van Swieten, J. C., & Heutink, P. (2008). Mutations in progranulin (GRN) within the spectrum of clinical and pathological phenotypes of frontotemporal dementia. *The Lancet Neurology*, 7, 965-974. https://doi.org/10.1016/s1474-4422%2808%2970194-7"),
    17: ("Takahashi & Strittmatter, 2025", "Takahashi, H., & Strittmatter, S. M. (2025). The role of endolysosomal progranulin and TMEM106B in neurodegenerative diseases. *Molecular Neurodegeneration*, 20. https://doi.org/10.1186/s13024-025-00873-6"),
    18: ("Zhou et al., 2017", "Zhou, X., Paushter, D. H., Feng, T., et al. (2017). Lysosomal processing of progranulin. *Molecular Neurodegeneration*, 12. https://doi.org/10.1186/s13024-017-0205-9"),
    19: ("Kafkas et al., 2017", "Kafkas, S., Dunham, I., & McEntyre, J. (2017). Literature evidence in open targets - a target validation platform. *Journal of Biomedical Semantics*, 8. https://doi.org/10.1186/s13326-017-0131-3"),
    20: ("Sadegh et al., 2020", "Sadegh, S., Matschinske, J., Blumenthal, D. B., et al. (2020). Exploring the SARS-CoV-2 virus-host-drug interactome for drug repurposing. *Nature Communications*, 11, 3518. https://doi.org/10.1038/s41467-020-17189-2"),
    21: ("Habibi et al., 2021", "Habibi, M., Taheri, G., & Aghdam, R. (2021). A SARS-CoV-2 (COVID-19) biological network to find targets for drug repurposing. *Scientific Reports*, 11, 9378. https://doi.org/10.1038/s41598-021-88427-w"),
    22: ("Kohler et al., 2008", "Kohler, S., Bauer, S., Horn, D., & Robinson, P. N. (2008). Walking the interactome for prioritization of candidate disease genes. *The American Journal of Human Genetics*, 82, 949-958. https://doi.org/10.1016/j.ajhg.2008.02.013"),
    23: ("Gordon et al., 2020", "Gordon, D. E., Jang, G. M., Bouhaddou, M., et al. (2020). A SARS-CoV-2 protein interaction map reveals targets for drug repurposing. *Nature*, 583, 459-468. https://doi.org/10.1038/s41586-020-2286-9"),
    24: ("Douaud et al., 2022", "Douaud, G., Lee, S., Alfaro-Almagro, F., et al. (2022). SARS-CoV-2 is associated with changes in brain structure in UK Biobank. *Nature*, 604, 697-707. https://doi.org/10.1038/s41586-022-04569-5"),
    25: ("Readhead et al., 2018", "Readhead, B., Haure-Mirande, J. V., Funk, C. C., et al. (2018). Multiscale analysis of independent Alzheimer's cohorts finds disruption of molecular, genetic, and clinical networks by human herpesvirus. *Neuron*, 99, 64-82.e7. https://doi.org/10.1016/j.neuron.2018.05.023"),
    26: ("Bjornevik et al., 2022", "Bjornevik, K., Cortese, M., Healy, B. C., et al. (2022). Longitudinal analysis reveals high prevalence of Epstein-Barr virus associated with multiple sclerosis. *Science*, 375, 296-301. https://doi.org/10.1126/science.abj8222"),
    27: ("Tang et al., 2016", "Tang, H., Hammack, C., Ogden, S. C., et al. (2016). Zika virus infects human cortical neural progenitors and attenuates their growth. *Cell Stem Cell*, 18, 587-590. https://doi.org/10.1016/j.stem.2016.02.016"),
    28: ("Barabasi et al., 2011", "Barabasi, A. L., Gulbahce, N., & Loscalzo, J. (2011). Network medicine: a network-based approach to human disease. *Nature Reviews Genetics*, 12, 56-68. https://doi.org/10.1038/nrg2918"),
    29: ("Ochoa et al., 2023", "Ochoa, D., Hercules, A., Carmona, M., et al. (2023). The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Research*, 51, D1353-D1359. https://doi.org/10.1093/nar/gkac1046"),
    30: ("Orchard et al., 2014", "Orchard, S., Ammari, M., Aranda, B., et al. (2014). The MIntAct project: IntAct as a common curation platform for 11 molecular interaction databases. *Nucleic Acids Research*, 42, D358-D363. https://doi.org/10.1093/nar/gkt1115"),
    31: ("Szklarczyk et al., 2023", "Szklarczyk, D., Kirsch, R., Koutrouli, M., et al. (2023). The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Research*, 51, D638-D646. https://doi.org/10.1093/nar/gkac1000"),
    32: ("UniProt Consortium, 2023", "UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51, D523-D531. https://doi.org/10.1093/nar/gkac1052"),
    33: ("Benjamini & Hochberg, 1995", "Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57, 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"),
    34: ("Elkan & Noto, 2008", "Elkan, C., & Noto, K. (2008). Learning classifiers from only positive and unlabeled data. *Proceedings of the 14th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, 213-220. https://doi.org/10.1145/1401890.1401920"),
    35: ("Breiman, 2001", "Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5-32. https://doi.org/10.1023/A:1010933404324"),
    36: ("Nadeau & Bengio, 2003", "Nadeau, C., & Bengio, Y. (2003). Inference for the generalization error. *Machine Learning*, 52, 239-281. https://doi.org/10.1023/A:1024068626366"),
    37: ("Saito & Rehmsmeier, 2015", "Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLOS ONE*, 10, e0118432. https://doi.org/10.1371/journal.pone.0118432"),
    38: ("Park & Marcotte, 2012", "Park, Y., & Marcotte, E. M. (2012). Flaws in evaluation schemes for pair-input computational predictions. *Nature Methods*, 9, 1134-1136. https://doi.org/10.1038/nmeth.2259"),
    39: ("Hooper et al., 2008", "Hooper, C., Killick, R., & Lovestone, S. (2008). The GSK3 hypothesis of Alzheimer's disease. *Journal of Neurochemistry*, 104, 1433-1439. https://doi.org/10.1111/j.1471-4159.2007.05194.x"),
    40: ("Yuan et al., 2019", "Yuan, J., Amin, P., & Ofengeim, D. (2019). Necroptosis and RIPK1-mediated neuroinflammation in CNS diseases. *Nature Reviews Neuroscience*, 20, 19-33. https://doi.org/10.1038/s41583-018-0093-1"),
    41: ("Selkoe & Hardy, 2016", "Selkoe, D. J., & Hardy, J. (2016). The amyloid hypothesis of Alzheimer's disease at 25 years. *EMBO Molecular Medicine*, 8, 595-608. https://doi.org/10.15252/emmm.201606210"),
    42: ("Alessi & Sammler, 2018", "Alessi, D. R., & Sammler, E. (2018). LRRK2 kinase in Parkinson's disease. *Science*, 360, 36-37. https://doi.org/10.1126/science.aar5683"),
    43: ("Vance et al., 2009", "Vance, C., Rogelj, B., Hortobagyi, T., et al. (2009). Mutations in FUS, an RNA processing protein, cause familial amyotrophic lateral sclerosis type 6. *Science*, 323, 1208-1211. https://doi.org/10.1126/science.1165942"),
    44: ("Andrews, 2025", "Andrews, S. (2025). RIPK1-mediated pathways and neurotoxic reactive astrocytes in neurodegeneration: a mini review. *Neurodegenerative Diseases: Current Research*, 4. https://doi.org/10.53043/ndcr-4-002"),
    45: ("Peng et al., 2014", "Peng, W., Wang, J., Chen, L., et al. (2014). Predicting protein functions by using unbalanced bi-random walk algorithm on protein-protein interaction network and functional interrelationship network. *Current Protein & Peptide Science*, 15, 529-539. https://doi.org/10.2174/1389203715666140724085224"),
    46: ("Lu et al., 2017", "Lu, S., Yan, Y., Li, Z., et al. (2017). Determination of genes related to uveitis by utilization of the random walk with restart algorithm on a protein-protein interaction network. *International Journal of Molecular Sciences*, 18, 1045. https://doi.org/10.3390/ijms18051045"),
    47: ("Lee & Nam, 2018", "Lee, I., & Nam, H. (2018). Identification of drug-target interaction by a random walk with restart method on an interactome network. *BMC Bioinformatics*, 19. https://doi.org/10.1186/s12859-018-2199-x"),
    48: ("George et al., 2019", "George, G., Valiya Parambath, S., Lokappa, S. B., et al. (2019). Construction of Parkinson's disease marker-based weighted protein-protein interaction network for prioritization of co-expressed genes. *Gene*, 697, 67-77. https://doi.org/10.1016/j.gene.2019.02.026"),
    49: ("Kaushal & Singh, 2020", "Kaushal, P., & Singh, S. (2020). Network-based disease gene prioritization based on protein-protein interaction networks. *Network Modeling Analysis in Health Informatics and Bioinformatics*, 9. https://doi.org/10.1007/s13721-020-00260-9"),
    50: ("Wallings et al., 2025", "Wallings, R. L., Gillett, D. A., Staley, H. A., et al. (2025). ASO-mediated knock-down of GPNMB in mutant-GRN and in Grn-deficient peripheral myeloid cells disrupts lysosomal function and immune responses. *Molecular Neurodegeneration*, 20. https://doi.org/10.1186/s13024-025-00829-w"),
}

def expand_bracket_group(m):
    inner = m.group(1)
    # Ignore non-citation brackets like [5 bins], [n=98], [0.656, 0.671]
    if not re.match(r"^[0-9,\s-]+$", inner):
        return m.group(0)
    nums = []
    for part in inner.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            nums.extend(range(int(a), int(b) + 1))
        else:
            nums.append(int(part))
    cites = [REFS[n][0] for n in nums if n in REFS]
    return "(" + "; ".join(cites) + ")"

def main():
    with open(MS_PATH, "r", encoding="utf-8") as f:
        txt = f.read()

    # Split off existing References section
    body = txt.split("## 6. References")[0].strip()

    # Update Title Page authors & corresponding author per Neuroinformatics
    body = body.replace(
        "**Parth Sharma1, Vandana1**\n\n1School of Bioengineering and Food Technology, Shoolini University, Solan, Himachal Pradesh, India",
        "**Parth Sharma1, Vandana Guleria1***\n\n1School of Bioengineering and Food Technology, Shoolini University, Solan, Himachal Pradesh, India\n\n*Corresponding author: Vandana Guleria (Shoolini University, Solan, Himachal Pradesh, India; e-mail and ORCID submitted via portal)"
    )

    # Convert [n] or [a-b, c] to (Author, Year; ...)
    body = re.sub(r"\[([0-9,\s-]+)\]", expand_bracket_group, body)

    # Clean up named author + citation duplicates like "Sadegh et al. (Sadegh et al., 2020)" -> "Sadegh et al. (2020)"
    for n, (cite, _) in REFS.items():
        auth_only = cite.split(",")[0]
        year_only = cite.split(",")[-1].strip()
        body = body.replace(f"{auth_only} ({cite})", f"{auth_only} ({year_only})")

    # Format figure captions per Neuroinformatics: **Fig. N** caption with no period after N and no period at end
    def fix_cap(m):
        num = m.group(1)
        cap = m.group(2).rstrip(".")
        return f"**Fig. {num}** {cap}"
    body = re.sub(r"\*Figure (\d+)\.\s+(.*?)\*", fix_cap, body)

    # Replace Declarations with Neuroinformatics-compliant Information Sharing Statement + Acknowledgments + Statements and Declarations
    decl_start = body.find("## 5. Declarations")
    if decl_start != -1:
        body = body[:decl_start].strip()

    info_sharing = """---

## Information Sharing Statement

All source datasets, scripts, audit tables, and figure-generation code supporting this study are publicly available without restriction at https://github.com/Parth-Sharma01/NeuroViro-Fusion-Audit. Primary data were obtained from public repositories: Open Targets Platform GraphQL API v4 (https://platform.opentargets.org/), EBI IntAct PSICQUIC (https://www.ebi.ac.uk/intact/), STRING API v12 (https://string-db.org/), and UniProtKB REST API (https://www.uniprot.org/).

## Acknowledgments

The authors acknowledge the public maintainers of Open Targets, EBI IntAct, STRING, and UniProtKB for providing open computational access to curated biological interaction and genetic association datasets.

## Statements and Declarations

Author Contributions: Parth Sharma conceived the audit pipeline, wrote the Python scripts, executed all statistical and cross-validation analyses, generated the figures, and drafted the manuscript. Vandana Guleria supervised the study, reviewed the methodology, and edited the manuscript. All authors read and approved the final manuscript.

Funding: No funds, grants, or other support was received for conducting this study.

Competing Interests: The authors have no relevant financial or non-financial interests to disclose.

Ethics Approval: Not applicable; this study analyzed only publicly available, non-human-identifiable molecular database records.

AI-Use Disclosure: Artificial intelligence tools were used to assist with Python scripting and copy editing; all data, statistical tests, and scientific conclusions were independently verified by the authors."""

    # Alphabetize all 50 references by first author's last name (case-insensitive)
    sorted_refs = sorted([v[1] for v in REFS.values()], key=lambda s: s.lower())
    ref_block = "## References\n\n" + "\n\n".join(sorted_refs) + "\n"

    final_md = body + "\n\n" + info_sharing + "\n\n---\n\n" + ref_block
    with open(MS_PATH, "w", encoding="utf-8") as f:
        f.write(final_md)
    print(f"Updated {MS_PATH} with {len(sorted_refs)} alphabetized APA references and Neuroinformatics structure.")

if __name__ == "__main__":
    main()
