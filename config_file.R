project_folder <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
tmp.path <- paste0(project_folder, "tempdata/")
data.path <- paste0(project_folder, "data/")
output.path <- paste0(project_folder, "GWASColoc/")
coloc.plots.path <- paste0(output.path, "plots/")
qtl.coloc.plots.path <- paste0(output.path, "qtl.plots/")
ld.path <- paste0(output.path, "LDvariants/")
genes.data <- "/lustre/groups/itg/teams/zeggini/projects/SCZ_T2D/data/UCSC_GRCh37_Genes_UniqueList.txt"

t2d.path <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/EUR_MetalFixed_LDSC-CORR_Results1TBL_rsid.gz"
t2d.indep.signals <- "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/T2D_indep_signals.txt"
t2d.ncontrols <- 1569734
t2d.ncases <- 242283

traits <- c("T2D", "AD")
t1.filepath <- paste0(data.path, traits[1], "_european.txt")
t1.indep.signals <- paste0(data.path, traits[1], "_eur_indep_loci.txt")
t1.ncases <- 242283
t1.ncontrols <- 1569734
t1.samplesize <- t1.ncases + t1.ncontrols
t2d.omim <- c("Aicardi-Goutieres syndrome", "Desbuquois dysplasia 1", "Mitchell-Riley syndrome",
              "MARTSOLF", "ACIDURIA", "Aicardi-Goutières", "FINCA")
adiposity <- c("body weight", "obesity", "BMI", "body mass", "body fat", "adipose tissue", "triglyceride",
               "fat cell", "lipid levels", "hyperlipidemia", "lipid homeostasis", "lipolysis",
               "lipoprotein", "cholesterol")
t1.terms <- c("insulin", "glycemia", "glucose", "diabetes", "pancreas", "beta-cell", "beta cell", "beta cells",
              "glucosuria", "hyperglycemia", "pancreatic", "pancreatitis", "gluconeogenesis", "hypoglycemia", 
              "glycogen", adiposity, t2d.omim)

t2.filepath <- paste0(data.path, traits[2], ".txt")
t2.indep.signals <- paste0(data.path, traits[2], "_indep_signals.txt")
t2.ncases <- 21982
t2.ncontrols <- 41944
t2.samplesize <- t2.ncases + t2.ncontrols
motoric <- c("locomotor",  "tremors", "hyperlocomotion", "limb grasping", "reflex", "jerky movement",
             "no spontaneous movement", "abnormal tail movements", "aphagia ", "ataxia", "dystonia", 
             "hemiparesis", "lethargy", "paralysis", "tactile stimuli",  "abnormal gait", "coordination",
             "stationary movement")
brain <- c("cerebellum", "cerebellar", "cranium", "dendrite", "dendritic", "cranial", "neuromuscular", "rhombomere", 
           "nervous system", "cerebral", "action potential", "nerve conduction", "temporal lobe", "neural",
           "neuron", "synaptic", "synapses", "synapse",  "brain morphology", "spike wave", "hippocampus", "neurotransmitter",
           "astrocytosis",  "myelination", "retrotrapezoid nucleus morphology", "craniopharyngeal ducts",
           "anterior commissure", "corpus callosum", "retrosplenial region", "myelin sheath", "paired-pulse facilitation",
           "astrocyte", "microglial", "amyloidosis", "amyloid", "axon extension", "microgliosis", "Purkinje cell")
behaviour <- c("attention", "impulsivity", "learning", "failure to thrive", "fear-related response")
psych <- c("bipolar", "cognitive", "cognition", "epilepsy", "psychosis","psychological", "anxiety",  "prepulse inhibition", 
           "hyperactivity",  "novel object", "abnormal behavior", "seizures",  "seizure", "kindling response", "depression",
           "delusion", "hallucinations", "paranoia", "disorganized speech", "preference behavior", "conditioning behavior",
           "new environment", "habituation", "response to novelty", "thigmotaxis", "avoidance behavior",
           "abnormal social investigation", "abnormal maternal nurturing", "sensory gating", 
           "sensorimotor gating")
ad.phen <- c("neurodegeneration", "working memory", "reference memory")
ad.omim <- c("Keutel syndrome", "Mitochondrial complex I deficiency, nuclear type 21", "PEHO syndrome", "Peroxisome biogenesis disorder", 
              "Glycosylphosphatidylinositol biosynthesis defect 11", "Acetyl-CoA carboxylase deficiency", "Charcot-Marie-Tooth disease", 
              "Hypomagnesemia", "Spinocerebellar ataxia", "Developmental and epileptic encephalopathy", "Acromesomelic dysplasia 1, Maroteaux type", 
              "Intellectual developmental disorder",  "Lissencephaly 10", "O'Donnell-Luria-Rodan syndrome", "Desbuquois dysplasia 1", 
              "Vertebral, cardiac, tracheoesophageal, renal, and limb defects",  "Aicardi-Goutieres syndrome")
t2.terms <- c(ad.phen, brain, psych, behaviour, ad.omim, motoric) 