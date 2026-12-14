# Documentation of how data/qpcr.csv and data/qpcr_wells.csv were made. Its inputs (the lab's qPCR workbook and run
# sheet) are not distributed; the outputs are in data/.
suppressPackageStartupMessages(library(tidyverse))

# 16S qPCR (core lab; QuantStudio 5, plates run 2025-09-16 and 2025-09-17) -> data/qpcr.csv (one row per sample)
# and data/qpcr_wells.csv (one row per well, incl. extraction blanks EB1-EB4), joined into the sample data of phy.tyler (data/phy.tyler.RData).
# Sources:
#   16SqPCR_Tyler.xlsx (core lab workbook): Qubit (stock DNA, ng/uL) and the dilution factor used for each Plate 1 sample.
#   Metadata_and_RawOutput_2025-11-03.csv (lab sheet): per-well Ct and Quantity (same values as the workbook),
#     plate, and stool weight (g). Its StockDNAconc/DilutionFactor columns are not used (the workbook is the lab's reference).
#   qpcrdata.csv (submitted analysis): only for the sample -> lab ID map; its qPCR values are not used.
# Dilution: extracts were diluted toward 9 ng/uL before qPCR, by a whole-number factor of at most 11
# (Qubit / 9, rounded); extracts below 9 ng/uL were run undiluted (factor 1). The workbook gives the factor for
# Plate 1 only; Plate 2 samples are filled in by the same rule, which is unambiguous there (every Plate 2 extract
# is either >= 99 ng/uL, factor 11, or < 9 ng/uL, factor 1).
# Units: copies.per.g = mean copies per well (2 uL template) x dilution factor / stool weight
#   = 16S copies in 2 uL of DNA extract per g of stool. The elution volume varied by sample and was not recorded,
#   so it is not applied.
f.mmf <- "data-raw/16SqPCR_Tyler.xlsx"
qubit <- readxl::read_excel(f.mmf,sheet="Qubit",.name_repair="minimal") %>%
  transmute(lab.id=str_remove(`Sample ID`,"\\."),qubit=as.numeric(`Qubit Value(ng/ul)`))
# Plate 1 dilution table: block headed "Sample ID | 16s Copies | Dilution factor" in 16SPCR_Analysis
a <- suppressMessages(readxl::read_excel(f.mmf,sheet="16SPCR_Analysis",col_names=FALSE,col_types="text"))
hdr <- which(a=="Dilution factor",arr.ind=TRUE)
stopifnot(nrow(hdr)==1)
dil.wb <- a[(hdr[1,"row"]+1):nrow(a),(hdr[1,"col"]-2):hdr[1,"col"]] %>%
  set_names("lab.id","qty.wb","dilution") %>%
  filter(str_detect(lab.id,"^TY?\\d+$")) %>%
  mutate(across(c(qty.wb,dilution),as.numeric))
lab <- read_csv("data-raw/Metadata_and_RawOutput_2025-11-03.csv",show_col_types=FALSE,col_select=-1) %>%
  filter(str_detect(SampleID,"^(T|EB)")) %>%
  transmute(lab.id=SampleID,plate=recode(qPCRplate,Plate1=1,PlateTwo=2),well=`Well Position`,
            ct=suppressWarnings(as.numeric(CT)),qty=Quantity,qty.mean=`Quantity Mean`,weight=SampleWeightG)
# sample -> lab ID; 2A's row in qpcrdata.csv carried TY2's values; 2A = TY1 (confirmed by the experimenter)
map <- read_csv("data-raw/qpcrdata.csv",show_col_types=FALSE) %>%
  transmute(sample,lab.id=if_else(sample=="TY.1_D0_NT","TY1",samplabel))
stopifnot(!anyDuplicated(map$lab.id))
qpcr <- lab %>% filter(str_detect(lab.id,"^T")) %>%
  group_by(lab.id,plate,weight,qty.mean) %>%
  summarize(ct.mean=mean(ct),n.wells=n(),.groups="drop") %>%
  left_join(qubit,by="lab.id") %>%
  left_join(dil.wb,by="lab.id") %>%
  mutate(dilution.rule=if_else(qubit<9,1,pmin(11,round(qubit/9))),
         dilution.source=if_else(is.na(dilution),"rule","workbook"),
         dilution=coalesce(dilution,dilution.rule),
         copies.per.g=qty.mean*dilution/weight)
# checks: workbook and lab sheet agree on quantities; rule only fills Plate 2, where it is unambiguous
stopifnot(all(abs(qpcr$qty.wb/qpcr$qty.mean-1)<1e-6,na.rm=TRUE),
          all(qpcr$dilution.source[qpcr$plate==1]=="workbook"),
          all(qpcr$dilution.source[qpcr$plate==2]=="rule"),
          with(filter(qpcr,plate==2),all(qubit<9 | qubit/9>=11)),
          !anyNA(qpcr$qubit),nrow(qpcr)==44,all(qpcr$n.wells==3))
qpcr <- map %>% left_join(qpcr,by="lab.id") %>%
  select(sample,lab.id,plate,qubit,dilution,dilution.source,weight,ct.mean,qty.mean,copies.per.g)
wells <- lab %>%
  left_join(qpcr %>% select(lab.id,sample,dilution),by="lab.id") %>%
  mutate(copies.per.g.well=qty*dilution/weight) %>%
  select(sample,lab.id,plate,well,ct,qty,copies.per.g.well)
write_csv(qpcr,"data/qpcr.csv")
write_csv(wells,"data/qpcr_wells.csv")
