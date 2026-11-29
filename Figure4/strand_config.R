
overlap.dir <- g4.input("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/3strandG4", "HEPG2_csRNAseq_PINTs_bidirectional_peaks_TSS_plus_overlap_ssG4seq_rep12_plus_peaks.bed")
output.dir <- g4.out("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/3strandG4")
peak.dir <- g4.input("1data/2eRNA", "1HEPG2/HEPG2_csRNAseq_PINTs_merged_peaks_named.bed")
enhancer.dir <- g4.input("2analysis/1state_eRNA/2state_category/3enhancer_state", "HEPG2_states_Activeenhancer_overlap_csRNAseq_PINTs_merged_peaks.bed")
cell.list <- c("HEPG2", "K562")
cell.folders <- c(HEPG2 = "1HEPG2", K562 = "2K562")
G4.replicates <- c(HEPG2 = "rep12", K562 = "rep123")
peak.list <- c("bidirectional", "unidirectional")
peak.folders <- c(bidirectional = "1bidirectional", unidirectional = "2unidirectional")
enhancer.list <- c("Genicenhancer", "Activeenhancer", "Weakenhancer")
category.list <- c("merged_enhancer", enhancer.list)
cell.labels <- c(HEPG2 = "HepG2", K562 = "K562")
cat.labels <- c(merged_enhancer = "All enhancer states", Genicenhancer = "Genic enhancer",
                Activeenhancer = "Active enhancer", Weakenhancer = "Weak enhancer")
peak.labels <- c(bidirectional = "Bidirectional", unidirectional = "Unidirectional")
strand.sign <- c(plus = "+", minus = "-")
status.list <- c("G4plus_only", "G4minus_only", "G4both", "G4none")
relative.list <- c("same_only", "opposite_only", "both", "none")
status.colors <- c(G4plus_only = "#CD5C5C", G4minus_only = "#347F86",
                    G4both = "#92719C", G4none = "#D8D8D8")
relative.colors <- c(same_only = "#CD5C5C", opposite_only = "#347F86",
                      both = "#92719C", none = "#D8D8D8")
font.family <- "sans"
figure.dpi <- 600
draw.plots <- TRUE
write.group.beds <- TRUE

check.G4.name <- TRUE

state.named.dir <- g4.input("2analysis/1state_eRNA/2state_category/2state_named", "HEPG2_states_Activeenhancer_named.bed")
hierarchy.draw.plots <- TRUE
joint.draw.plots <- TRUE
hierarchy.plot.categories <- "merged_enhancer"
hierarchy.collapse.states <- TRUE
hierarchy.enhancer.color <- "#4D8A72"
hierarchy.overview <- FALSE
hierarchy.transcribed.detail <- TRUE
hierarchy.figure.dpi <- figure.dpi
hierarchy.state.colors <- c(Genicenhancer = "#3FAD99", Activeenhancer = "#268D66",
                            Weakenhancer = "#6CAB46")
hierarchy.transcription.colors <- c(transcribed = "#CD5C5C", non_transcribed = "#347F86")
hierarchy.peak.colors <- c(bidirectional_only = "#638BA8", unidirectional_only = "#C79A64",
                           both_peak_types = "#92719C")
hierarchy.G4.colors <- c(status.colors, no_TSS = "#F0E9DC")
supporting.draw.plots <- TRUE
supporting.categories <- "merged_enhancer"
supporting.stages <- c("peak_class", "strand_G4")
supporting.formats <- "donut"
legacy.peak.plots <- FALSE
