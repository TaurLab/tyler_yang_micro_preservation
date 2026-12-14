# Revision figures, tables and numbers: "High-resolution assessment of fecal microbiome integrity across practical
# storage conditions and extreme treatments" (Scientific Reports, revised submission).
#
# One environment per item, named by its number in the revised paper: fig.1 ... fig.6, fig.s1 ... fig.s12,
# tbl.s1, tbl.s2, data.s1. Each figure holds the plot in $g and its saved size in $width, $height, $units;
# each table holds the typeset table in $gt and the values in $data. Results used by several items live in
# shared environments: stats (PERMANOVA, dispersion, models), aldex (ALDEx2) and precision (duplicate aliquots).
# Numbers that appear only in the manuscript text: ms.*.
# The `if (FALSE)` block at the end writes everything to plots/.
#
# Sections: setup -> functions -> qPCR -> plotting elements -> shared results -> main figures -> supplementary
# figures -> supplementary tables and data -> text numbers -> save.


# setup (run) -------------------------------------------------------------------------------------------------

library(yingtools2)
library(tidyverse)
library(phyloseq)
library(ggh4x)
library(vegan)
library(ggrepel)
library(decontam)
library(emmeans) # for contrasts
library(gt) # formatted tables

load("data/phy.tyler.RData")
trace_tbl.tyler <- read_csv("data/read_tracking.csv",show_col_types=FALSE)  # DADA2 read tracking per sample

# correct negative phylo tree lengths
tr <- phy_tree(phy.tyler)
tr$edge.length[tr$edge.length<0] <- 0
phy_tree(phy.tyler) <- tr
rm(tr)

# PCR neg control for experiment 2
phy.pcrneg.control <- read_rds("data/phy.pcrneg.control.rds") %>%
  select_tax_table(otu,Superkingdom,Phylum,Class,Order,Family,Genus,Species) %>%
  mutate_sample_data(sample=str_replace(sample,"..pool1161",""),
                     lbl="PCRNeg",lbl2="PCRNeg",lbl3="PCRNeg",
                     treatment="PCRNeg")

# use updated taxonomy
load("data/new_taxonomy.RData",envir=newtax <- new.env())
t.old <- phy.tyler %>% get.tax()
t.new <- t.old %>% select(otu) %>%
  left_join(newtax$t2,by="otu") %>%
  select(otu,Domain,Phylum,Class,Order,Family,Genus,Species)
tax_table(phy.tyler) <- set.tax(t.new)

t.old.pcrneg <- phy.pcrneg.control %>% get.tax()
t.new.pcrneg <- t.old.pcrneg %>% select(otu) %>%
  left_join(newtax$t2,by="otu") %>%
  select(otu,Domain,Phylum,Class,Order,Family,Genus,Species)
tax_table(phy.pcrneg.control) <- set.tax(t.new.pcrneg)
rm(t.old,t.new,t.old.pcrneg,t.new.pcrneg,newtax)

# modify sample_data
# qPCR columns (built by data-raw/make_qpcr.R) are kept aside for the corrected qPCR section and removed from the
# sample data, so later joins of qpcr.tbl don't clash with them
qpcr.samp <- phy.tyler %>% get.samp() %>% select(sample,lab.id,qubit,starts_with("qpcr."))
s.tyler <- phy.tyler %>% get.samp() %>%
  select(-lab.id,-qubit,-starts_with("qpcr.")) %>%
  left_join(trace_tbl.tyler,by="sample") %>%
  mutate(temp=ifelse(sample %in% c("1A","1B"),"n/a",temp),
         temp=factor(temp,levels=c("n/a","-80C", "-20C", "4C", "room temp")),
         days=as.numeric(str_replace(time,"day ","")),
         time=fct_reorder(time,days),
         time=fct_relabel(time,~str_replace(.x,"day","Day")),
         treatment=factor(treatment,levels=c("none", "75C", "UV", "75C+UV", "autoclave", "autoclave+UV", "UV DNA")),
         sample_number=order(order(treatment,temp,time)),
         letter=str_extract(sample,"(?<=^[0-9]{1,2})[AB]"),
         sample2=paste(treatment,temp,storage,time,sample_number,sep="|"),
         sample2=fct_reordern(sample2,sample_number),
         sample.comparator=case_when(
           experiment==1 ~ "1A",
           experiment==2 ~ "TY.1_D0_NT"
         )) %>%
  group_by(experiment) %>%
  # make a new sample label
  mutate(ord=order(order(experiment,temp,treatment,time,letter)),
         lbl=paste0(experiment,LETTERS[ord]),
         lbl.comparator=lbl[match(sample.comparator,sample)],
         temp.abbrev=case_match(temp,"room temp"~"RT",.default=temp),
         treatment.abbrev=str_replace(treatment,"autoclave","auto"),
         time.abbrev=paste0("d",days),
         lbl2=str_glue("{lbl} ({treatment.abbrev}|{time.abbrev},{temp.abbrev})"),
         lbl3=ifelse(experiment==1,
                     str_glue("{lbl} ({time.abbrev},{temp.abbrev})"),
                     str_glue("{lbl} ({treatment.abbrev}|{time.abbrev})"))) %>%
  ungroup() 
sample_data(phy.tyler) <- s.tyler %>% set.samp()

# custom palette
pal <- list("Bacteroidota (phylum)"=Phylum %in% c("Bacteroidetes", "Bacteroidota") ~ shades("#51AB9B", variation = 0.25),
            "Lachnospiraceae (family)"=Family == "Lachnospiraceae" ~ shades("#EC9B96", variation = 0.25),
            "Oscillospiraceae (family)"=Family %in% c("Ruminococcaceae", "Oscillospiraceae") ~ shades("#9AAE73", variation = 0.25),
            "Other Eubacteriales (order)"=Order %in% c("Clostridiales", "Eubacteriales") ~ shades("#9C854E", variation = 0.25),
            "Actinomycetota (phylum)"=Phylum %in% c("Actinobacteria", "Actinomycetota") ~ shades("#A77097", variation = 0.25),
            # "Enterococcus (genus)"=Genus == "Enterococcus" ~ shades("#129246", variation = 0.15),
            # "Streptococcus (genus)"=Genus == "Streptococcus" ~ shades("#9FB846", variation = 0.15),
            # "Staphylococcus (genus)"=Genus == "Staphylococcus" ~ shades("#f1eb25", variation = 0.15),
            # "Lactobacillus (genus)"=Genus == "Lactobacillus" ~ shades("#3b51a3", variation = 0.15),
            "Pseudomonadota (phylum)"=Phylum %in% c("Proteobacteria", "Pseudomonadota") ~ shades("red", variation = 0.4),
            "Other Bacteria"=TRUE ~ shades("gray", variation = 0.25))

add_dist <- function(phy,method,comparator=NULL,varname=NULL) {
  # phy=phy1;method="horn";sample0="1A"
  varname <- enquo(varname)
  if (rlang::quo_is_null(varname)) {
    varname <- paste0("dist_",method)  
  } else {
    varname <- as_label(varname)
  }
  s <- get.samp(phy)
  samp2 <- s$sample
  if (is.null(comparator)) {
    samp1 <- s$sample.comparator  
  } else {
    samp1 <- rep_along(samp2,comparator)
  }
  pw <- calc.pairwise(sample1=samp1,sample2=samp2,method=method,phy=phy)
  new.s <- s %>% mutate(!!varname:=pw)
  sample_data(phy) <- new.s %>% set.samp()
  cli::cli_alert("added var: {.pkg {varname}} (comparator={unique(samp1)})")
  return(phy)
}

# phy1 (first experiment) and phy2 (second experiment) (run) ------------------------------------------------

phy1 <- phy.tyler %>% 
  filter(experiment==1) %>%
  mutate_sample_data(baseline=sample==sample.comparator,
                     celsius=ifelse(temp=="room temp",20,as.numeric(str_replace(temp,"C",""))),
                     time.num=days,
                     time.rank=dense_rank(days),
                     temp.num=celsius,
                     temp.rank=dense_rank(temp.num),
                     # qpcr.totalseqs=coalesce(qpcr.totalseqs,100),
                     # for formatting purposes
                     timelabel=ifelse(time=="Day 0","","Storage Time"),
                     templabel="Storage Temperature",
                     # time=fct_recode(time,"Day 0 (Baseline)"="Day 0"),
                     letter.rev=fct_rev(letter),
                     xtitle.lbl="'Storage Temperature / Storage Time'",
                     time.lbl=fct_relabel(time,function(x) paste0("'",x,"'")),
                     temp.lbl=fct_recode(temp,"italic('(n/a)')"="n/a",
                                         "-80*degree*C"="-80C",
                                         "-20*degree*C"="-20C",
                                         "4*degree*C"="4C",
                                         "'room temp'"="room temp"),
                     lbl=fct_reordern(lbl,lbl),
                     lbl2=fct_reordern(lbl2,lbl),
                     lbl3=fct_reordern(lbl3,lbl)) %>%
  add_dist("pct.bray") %>%
  add_dist("horn") %>%
  add_dist("mean.horn") %>%
  add_dist("unfold.horn")


phy2.contam <- phy.tyler %>%
  filter(experiment==2) %>%
  mutate(baseline=sample==sample.comparator,
         time.num=days,
         time.rank=dense_rank(time.num),
         uv=fct_relevel(uv,"no UV"),
         heat=fct_relevel(heat,"no heat"),
         heat.75C=heat=="75C",
         heat.autoclave=heat=="autoclave",
         uv.dna=uv=="UV DNA",
         uv.sample=uv=="UV",
         # qpcr.totalseqs=coalesce(qpcr.totalseqs,100),
         # for formatting purposes
         timelabel="Storage Time",
         treatmentlabel="Treatment",
         letter=factor(1),
         xtitle.lbl="'Sample Treatment / Open Storage Time'",
         time.lbl=fct_relabel(time,function(x) paste0("'",x,"'")),
         treatment.lbl=fct_recode(treatment,
                                  "italic(none)"="none",
                                  "75*degree*C"="75C",
                                  "'UV'"="UV",
                                  "75*degree*C+UV"="75C+UV",
                                  "'autoclave'"="autoclave",
                                  "'autoclave'+'UV'"="autoclave+UV",
                                  "'UV DNA'"="UV DNA"))


phy2.with.pcrneg <- phy.combine(phy2.contam,phy.pcrneg.control) %>%
  mutate(lbl=fct_reordern(lbl,lbl),
         lbl2=fct_reordern(lbl2,lbl),
         lbl3=fct_reordern(lbl3,lbl),
         treatment=factor(treatment,levels=c("none", "75C", "UV", "75C+UV", "autoclave", "autoclave+UV", "UV DNA", "PCRNeg")),
         is.neg.control=sample=="PCRNeg4") %>%
  mutate_tax_table(not.contam=isNotContaminant(.,neg="is.neg.control"))
phy2 <- phy2.with.pcrneg %>% 
  filter(as.logical(not.contam),!is.neg.control) %>%
  select(-not.contam) %>%
  add_dist("horn",comparator="TY.1_D0_NT",varname=dist_2A) %>%
  add_dist("mean.horn",comparator="TY.1_D0_NT",varname=dist_2A_meanhorn) %>%
  add_dist("horn",comparator="PCRNeg4",varname=dist_PCRNeg)


# functions (run) -----------------------------------------------------------------------------------------------

# PCoA of a distance matrix, with axis titles giving the % of variance (corrected eigenvalues when a correction
# was needed, e.g. Horn; Aitchison is Euclidean)
pcoa.axes <- function(phy,dist) {
  ord <- phy.ordinate(phy,method="PCoA",distance=dist)
  axes <- (ord$obj$values$Rel_corr_eig %||% ord$obj$values$Relative_eig) %>%
    imap(~{
      var <- paste0("PC",.y)
      pct <- scales::label_percent(accuracy=0.1)(.x)
      str_glue("{var} ({pct})")
    })
  list(ord=ord,ord.axes=axes)
}

# Aitchison distance: Euclidean distance between ALDEx2 CLR instances (log2, denom all),
# averaged over the Dirichlet Monte Carlo draws (not the distance between averaged CLRs).
# Use with calc.distance(phy, ~aldex.aitchison(.x)); set a seed first.
aldex.aitchison <- function(phy,mc.samples=128,denom="all") {
  reads <- get.otu(phy,as.matrix=TRUE)
  x <- ALDEx2::aldex.clr(reads,conds=rep("all",ncol(reads)),mc.samples=mc.samples,
                         denom=denom,verbose=FALSE)
  inst <- ALDEx2::getMonteCarloInstances(x)
  stopifnot(identical(names(inst),colnames(reads)))
  d <- map(seq_len(mc.samples),function(k) {
    clr <- inst %>% map(~.x[,k]) %>% do.call(cbind,.)
    dist(t(clr))
  })
  Reduce(`+`,d)/mc.samples
}

# PCoA with separated legend blocks: colour + shape = group, point size = time
# (grey glyph in the size key). pc = pcoa.axes() output; text sizes for ~130 mm width.
plot.pcoa.key <- function(pc,group,group.title,colors,shapes,sizes,
                          time.title="Storage time\n(point size)") {
  d <- pc$ord$data %>% mutate(group=.data[[group]],lbl=as.character(lbl))
  breaks <- levels(d$group)
  labels <- parse(text=breaks)
  ggplot(d,aes(x=axis1,y=axis2)) +
    geom_point(aes(fill=group,color=group,shape=group,size=time),alpha=0.8) +
    geom_text_repel(aes(label=lbl),size=7/.pt,seed=1,max.overlaps=Inf,
                    min.segment.length=0.3,box.padding=0.15) +
    scale_color_manual(group.title,values=colors,breaks=breaks,labels=labels) +
    scale_fill_manual(group.title,values=colors,breaks=breaks,labels=labels) +
    scale_shape_manual(group.title,values=shapes,breaks=breaks,labels=labels) +
    scale_size_manual(time.title,values=sizes) +
    guides(fill=guide_legend(order=1,override.aes=list(size=2.5)),
           color=guide_legend(order=1),shape=guide_legend(order=1),
           size=guide_legend(order=2,override.aes=list(shape=21,fill="grey60",color="grey25"))) +
    xlab(pc$ord.axes[[1]]) + ylab(pc$ord.axes[[2]]) +
    theme_bw(base_size=8) +
    theme(!!!theme.settings,
          aspect.ratio=1,
          legend.key.size=unit(9,"pt"),
          legend.title=element_text(size=7),
          legend.text=element_text(size=7),
          legend.spacing.y=unit(10,"pt"))
}

# ymax = top of the y axis (1 = no headroom; exp 2 needs some for its tall "unique ASVs" brackets);
# bracket.lift = gap between the tallest unique-ASV bar and the bracket line, in transformed y units
make.step2 <- function(samples,phy,dist,aspect.ratio=1,ymax=1,bracket.lift=0.6) {
  # samples = c("1B","1U","1W","1Y");phy=phy1;dist=quo(dist_horn);rows=2;aspect.ratio=1
  # samples <- samples.compare.all
  # dist=quo(dist_horn)
  # phy=phy1
  # rows=2
  # aspect.ratio=1
  dist <- enquo(dist)
  phy1.compare <- phy %>%
    mutate(compare=lbl %in% samples,
           dist=!!dist,
           lbl.compare=str_glue("{lbl3} (vs. {lbl.comparator})")) %>%
    filter(compare|baseline)
  otu1base <- phy1.compare %>%
    filter(baseline,prune_unused_taxa=FALSE) %>%
    get.otu.melt(filter.zero=FALSE) %>%
    transmute(otu,pctseqs0=pctseqs)
  otu1compare <- phy1.compare %>%
    filter(compare,prune_unused_taxa=FALSE) %>%
    get.otu.melt(filter.zero=FALSE) %>%
    left_join(otu1base,by="otu") %>%
    filter(pctseqs>0|pctseqs0>0) %>%
    group_by(sample) %>%
    arrange(desc(pctseqs0),desc(pctseqs)) %>%
    mutate(col=row_number(),
           extra=pctseqs0==0 & pctseqs>0) %>%
    ungroup()
  maxcol <- max(otu1compare$col)
  # bracket line: lifted a fixed distance above the tallest unique-ASV bar on the transformed (display) scale, so
  # its square legs (fixed length in mm, pointing down) clear the bars and the floor at every height
  y.trans <- log_epsilon_trans(0.001)
  otu1compare <- otu1compare %>%
    group_by(sample) %>%
    mutate(bracket.y=if (any(extra)) { y.trans$inverse(y.trans$transform(max(pctseqs[extra]))+bracket.lift) } else { NA_real_ }) %>%
    ungroup()

  s1compare <- phy1.compare %>%
    filter(compare,prune_unused_taxa=FALSE) %>%
    get.samp(stats=TRUE) %>%
    left_join(qpcr.tbl %>% select(sample,qubit),by="sample") %>%
    # final read depth in each panel; DNA-yield flag only in the first experiment
    # (in the second, Qubit does not track bacterial template, so low-template samples are
    # named in the legend instead, as in Fig 4)
    mutate(qc=case_when(experiment!=1 ~ "",
                        is.na(qubit) ~ "\nDNA below Qubit range",
                        qubit<9 ~ "\n(low DNA yield)",
                        TRUE ~ ""),
           label=str_glue("Sample {lbl}\nHorn={sprintf('%.3f',dist)}\n{format(nseqs,big.mark=',')} reads{qc}"))
  g1.asv <- ggplot() +
    geom_col(data=otu1compare,aes(x=col,y=pctseqs,fill=otu)) +
    geom_step(data=otu1compare,aes(x=col,y=pctseqs0),direction="mid") +
    # lineheight 0.9 + vjust 1.06: tighter label, top line clear of the strip above
    geom_text(data=s1compare,aes(x=Inf,y=Inf,label=label),hjust=1,vjust=1.06,lineheight=0.9,color="blue") +
    geom_rect(data=s1compare,aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf,linetype=baseline),
              fill=NA,color="blue",show.legend=FALSE) +
    # no y headroom above 1, so the bars fill the panel.
    expand_limits(x=maxcol,y=ymax) +
    scale_linetype_manual(values=c("TRUE"="longdash","FALSE"=NA)) +
    yingtools2::geom_bracket(data=filter(otu1compare,extra),
                             aes(x=col-0.5,xend=col+0.5,y=bracket.y,
                                 label="unique\nASVs"), fontsize=3,
                             tip="square") +
    scale_fill_taxonomy(name="Bacterial Taxa",data=otu1compare,fill=otu,tax.palette=pal) +
    scale_y_continuous("Relative Abundance",trans=log_epsilon_trans(0.001),breaks=c(0,10^(-3:0))) +
    ggplot2::labs(x="Bacterial strain (ASV)") +
    # no panel border: theme_bw's border is drawn on top and would hide the dashed baseline box
    theme(!!!theme.settings,
          panel.border = element_blank(),
          axis.line = element_line(),
          legend.key.size = unit(0.85,"lines"),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank()
          )
  g1.asv
}

# facet_manual() with the strip lines of facet_nested(), so S4 and S10 match the other figures.
# facet_manual() has no nest_line, so its finish step adds them, as ggh4x's add_nest_indicator() does: a line
# under every strip layer except the last `skip` (S4: day + the invisible letter layer -> 2), and a full-width
# rule on top of the first row of strips (in the other figures that rule sits under the overall title strip;
# here the title is a plot title).
facet_manual_nested <- function(...,skip=1,resect=unit(3,"pt"),nest_line=element_line()) {
  f <- ggh4x::facet_manual(...)
  ggproto(NULL,f,
          finish_panels=function(self,panels,layout,params,theme) {
            line <- merge_element(nest_line,calc_element("line",theme))
            is.top <- grepl("^strip-t",panels$layout$name)
            idx <- which(is.top)
            for (i in idx) {
              gt <- panels$grobs[[i]]
              t <- gt$layout$t[1]
              if (t <= nrow(gt)-skip) {
                ind <- element_grob(line,x=unit(c(0,1),"npc")+c(1,-1)*resect,y=c(0,0))
                panels$grobs[[i]] <- gtable::gtable_add_grob(gt,ind,t=t,l=gt$layout$l[1],r=gt$layout$r[1],
                                                             z=Inf,name="nester",clip="off")
                panels$layout$z[i] <- panels$layout$z[i]+nrow(gt)-t
              }
            }
            top <- min(panels$layout$t[is.top])
            rule <- element_grob(line,x=unit(c(0,1),"npc")+c(1,-1)*resect,y=c(1,1))
            gtable::gtable_add_grob(panels,rule,t=top,l=min(panels$layout$l[is.top]),r=max(panels$layout$r[is.top]),
                                    z=Inf,name="title-rule",clip="off")
          })
}

taxranks <- c("Domain","Phylum","Class","Order","Family","Genus","Species")
prune0 <- function(phy) { prune_taxa(taxa_sums(phy)>0,phy) }
collapse.level <- function(phy,level="ASV") {
  if (level=="ASV") {
    return(phy)
  }
  phy.collapse(phy,taxranks=taxranks[1:match(level,taxranks)])
}
# readable label from the deepest rank present (not the ASV_..._ntaxa= name); ASV level adds the ASV id
taxon.label <- function(tax,level="ASV") {
  rk <- intersect(rev(taxranks),names(tax))
  lbl <- tax[[rk[1]]]
  if (level=="ASV") {
    lbl <- str_glue("{lbl} ({str_extract(tax$otu,'^ASV_[0-9]+')})")
  }
  as.character(lbl)
}
term.labels <- c("temp"="Temperature","time"="Storage time","temp:time"="Temperature × time","time:temp"="Temperature × time",
                 "heat.75C"="75 °C","uv.sample"="UV (sample)","heat.autoclave"="Autoclave","uv.dna"="UV (DNA)")
exp.labels <- c("exp1"="First experiment","exp2"="Second experiment")
# full adonis2 table, long form
adonis.table <- function(dist,s,form,by="terms",permutations=1e5,seed=1) {
  f <- as.formula(paste("dist",paste(deparse(form),collapse="")))
  set.seed(seed)
  vegan::adonis2(f,data=s,permutations=permutations,by=by) %>%
    as.data.frame() %>% rownames_to_column("term") %>% as_tibble() %>%
    transmute(formula=paste(deparse(form),collapse=""),by,n=nrow(s),term,Df,SumOfSqs,R2,F,P=`Pr(>F)`)
}
# bias.adjust: small groups (e.g. the 2-sample baseline) otherwise look tight by construction
betadisper.table <- function(dist,s,term,permutations=1e5,seed=1) {
  bd <- vegan::betadisper(dist,factor(s[[term]]),bias.adjust=TRUE)
  set.seed(seed)
  pt <- vegan::permutest(bd,permutations=permutations)
  tibble(term=term,F.disp=pt$tab["Groups","F"],P.disp=pt$tab["Groups","Pr(>F)"],
         group.dispersion=paste(names(bd$group.distances),round(bd$group.distances,3),sep=" ",collapse="; "))
}
# pairwise PERMANOVA with permutations actually applied (pairwiseAdonis ignores nperm without strata);
# sequential with the term first, as pairwiseAdonis::pairwise.adonis2; BH across all pairs of a term
pairwise.permanova <- function(dist,s,term,covars=NULL,permutations=1e5,seed=1) {
  m <- as.matrix(dist)
  combn(levels(factor(s[[term]])),2,simplify=FALSE) %>%
    map(function(pr) {
      keep <- s[[term]] %in% pr
      d <- as.dist(m[keep,keep])
      ss <- s[keep,,drop=FALSE] %>% mutate(!!term:=droplevels(factor(.data[[term]])))
      covars.ok <- covars[map_lgl(covars,~n_distinct(ss[[.x]])>1)]
      f <- as.formula(paste("d ~",paste(c(term,covars.ok),collapse=" + ")))
      set.seed(seed)
      a <- vegan::adonis2(f,data=ss,permutations=permutations,by="terms")
      tibble(term=term,pair=paste(pr,collapse=" vs "),n=sum(keep),covariates=paste(covars.ok,collapse=" + "),
             Df=a[term,"Df"],Df.res=a["Residual","Df"],R2=a[term,"R2"],F=a[term,"F"],P=a[term,"Pr(>F)"])
    }) %>% list_rbind() %>%
    mutate(P.BH=p.adjust(P,"BH"))
}
# per-term omnibus F (type II: drop the term) on every ALDEx2 Monte Carlo instance; expected P and BH, as ALDEx2 does
aldex.omnibus <- function(x,X,terms) {
  inst <- ALDEx2::getMonteCarloInstances(x)
  assign.cols <- attr(X,"assign")
  lbls <- attr(terms(as.formula(paste("~",paste(terms,collapse="+")))),"term.labels")
  map(seq_len(ncol(inst[[1]])),function(k) {
    Y <- inst %>% map(~.x[,k]) %>% do.call(cbind,.) %>% t()
    rss.full <- colSums(qr.resid(qr(X),Y)^2)
    ss.tot <- colSums(sweep(Y,2,colMeans(Y))^2)
    df2 <- nrow(X)-qr(X)$rank
    map(seq_along(lbls),function(j) {
      Xr <- X[,assign.cols!=j,drop=FALSE]
      rss.red <- colSums(qr.resid(qr(Xr),Y)^2)
      df1 <- qr(X)$rank-qr(Xr)$rank
      p <- pf(((rss.red-rss.full)/df1)/(rss.full/df2),df1,df2,lower.tail=FALSE)
      tibble(taxon=colnames(Y),term=lbls[j],R2=(rss.red-rss.full)/ss.tot,p=p,p.BH=p.adjust(p,"BH"))
    }) %>% list_rbind()
  }) %>% list_rbind() %>%
    group_by(taxon,term) %>% summarize(R2=mean(R2),ep=mean(p),eBH=mean(p.BH),.groups="drop")
}
# ALDEx2 two-group comparison (Welch t on CLR + effect size), sign forced to alt - ref
aldex.two.group <- function(phy,var,ref,alt,level="Species",mc.samples=128,seed=1) {
  p <- phy %>% filter(!!sym(var) %in% c(ref,alt)) %>% prune0() %>% collapse.level(level) %>% prune0()
  conds <- if_else(get.samp(p)[[var]]==alt,alt,ref)
  set.seed(seed)
  x <- ALDEx2::aldex.clr(get.otu(p,as.matrix=TRUE),conds,mc.samples=mc.samples,denom="all",verbose=FALSE)
  tt <- ALDEx2::aldex.ttest(x)
  ef <- ALDEx2::aldex.effect(x,verbose=FALSE)
  # ALDEx2 orders groups alphabetically
  sgn <- sign(median((ef[[paste0("rab.win.",alt)]]-ef[[paste0("rab.win.",ref)]])/ef$diff.btw,na.rm=TRUE))
  tax <- get.tax(p) %>% mutate(label=taxon.label(.,level))
  bind_cols(rownames_to_column(ef,"taxon"),tt) %>% as_tibble() %>%
    mutate(diff.btw=sgn*diff.btw,effect=sgn*effect) %>%
    rename(rab.win.ref=!!paste0("rab.win.",ref),rab.win.alt=!!paste0("rab.win.",alt)) %>%
    left_join(tax %>% select(taxon=otu,label,Phylum,Family,Genus,Species),by="taxon") %>%
    mutate(comparison=paste(alt,"vs",ref),n.ref=sum(conds==ref),n.alt=sum(conds==alt))
}
gt.style <- function(g) {
  g %>% tab_options(table.font.size=px(10),data_row.padding=px(2))
}
# stats strip drawn under a figure (PERMANOVA under the PCoAs, models under S1, S3, S8, S9).
# d = character table; sub.rows = header rows of a sub-block (thin rule above). Returns the grob and its
# height ratio for a plot of plot.mm height (7-pt rows ~4.2 mm each; rows scale with base.size).
strip.grob <- function(d,title,sub.rows=character(0),plot.mm=100,base.size=7) {
  tg <- gridExtra::tableGrob(d,rows=NULL,
                             theme=gridExtra::ttheme_minimal(base_size=base.size,padding=unit(c(6,2.5),"pt"),
                                                             core=list(fg_params=list(hjust=0,x=0.04)),
                                                             colhead=list(fg_params=list(hjust=0,x=0.04,fontface="bold"))))
  # rules above/below the header and at the bottom (gtable row = data row + 1)
  tg <- gtable::gtable_add_grob(tg,grobs=list(grid::segmentsGrob(y0=1,y1=1,gp=grid::gpar(lwd=0.8)),
                                              grid::segmentsGrob(y0=0,y1=0,gp=grid::gpar(lwd=0.5)),
                                              grid::segmentsGrob(y0=0,y1=0,gp=grid::gpar(lwd=0.8))),
                                t=c(1,1,nrow(tg)),b=c(1,1,nrow(tg)),l=1,r=ncol(tg))
  for (r in which(d[[1]] %in% sub.rows)) {
    tg <- gtable::gtable_add_grob(tg,grid::segmentsGrob(y0=1,y1=1,gp=grid::gpar(lwd=0.4,col="grey50")),
                                  t=r+1,l=1,r=ncol(tg))
  }
  tg <- gtable::gtable_add_rows(tg,unit(1.6,"lines"),pos=0)
  tg <- gtable::gtable_add_grob(tg,grid::textGrob(title,x=0.02,hjust=0,gp=grid::gpar(fontsize=base.size+1,fontface="bold")),
                                t=1,l=1,r=ncol(tg))
  tg <- gtable::gtable_add_rows(tg,unit(0.8,"lines"))
  list(strip=patchwork::wrap_elements(full=tg),ratio=(4.2*base.size/7*(nrow(d)+1)+2)/plot.mm)
}

fmt.p <- function(p) { case_when(is.na(p) ~ "", p<0.001 ~ "<0.001", TRUE ~ sprintf("%.3f",p)) }

# PERMANOVA strip drawn under each PCoA (Figs 2, 5, S2, S7), from `stats`: terms (R², pseudo-F, P, bias-adjusted
# dispersion P) + planned pairwise rows, only for terms significant overall with > 2 levels: neighbouring days;
# each temperature vs -80 °C (reference standard; the 2-sample baseline cannot reach small P). BH within each
# set of 3.
pcoa.strip <- function(.exp,.metric) {
  planned.pairs <- list(time=c("Day 0 vs Day 3","Day 3 vs Day 8","Day 8 vs Day 11"),
                        temp=c("-80C vs -20C","-80C vs 4C","-80C vs room temp"))
  pair.labels <- c("Day 0 vs Day 3"="Day 0 vs 3","Day 3 vs Day 8"="Day 3 vs 8","Day 8 vs Day 11"="Day 8 vs 11",
                   "-80C vs -20C"="−80 vs −20 °C","-80C vs 4C"="−80 vs 4 °C","-80C vs room temp"="−80 °C vs RT")
  blank.row <- function(lbl) { tibble(Term=lbl,`R²`="",`Pseudo-F (df)`="",P="",`Dispersion P`="") }
  pd <- stats$perm.disp %>% filter(exp==.exp,metric==.metric)
  df.res <- stats$perm %>% filter(exp==.exp,metric==.metric,term=="Residual") %>% pull(Df)
  d <- pd %>%
    transmute(Term=recode(term,!!!term.labels),`R²`=sprintf("%.3f",R2),
              `Pseudo-F (df)`=sprintf("%.2f (%d, %d)",F,as.integer(Df),as.integer(df.res)),
              P=fmt.p(P),`Dispersion P`=fmt.p(P.disp)) %>%
    bind_rows(blank.row("Residual") %>% mutate(`R²`=sprintf("%.3f",pd$resid.R2[1])))
  sig.terms <- pd %>% filter(term %in% names(planned.pairs),P<0.05) %>% pull(term)
  pw <- stats$pairwise %>%
    filter(exp==.exp,metric==.metric,term %in% sig.terms) %>%
    filter(map2_lgl(term,pair,~.y %in% planned.pairs[[.x]])) %>%
    group_by(term) %>% mutate(P.set=p.adjust(P,"BH")) %>% ungroup() %>%
    arrange(match(term,c("temp","time")),match(pair,unlist(planned.pairs)))
  if (nrow(pw)>0) {
    d <- d %>% bind_rows(blank.row("Pairwise"),
                         pw %>% transmute(Term=paste0("   ",pair.labels[pair]),`R²`=sprintf("%.3f",R2),
                                          `Pseudo-F (df)`=sprintf("%.2f (%d, %d)",F,as.integer(Df),as.integer(Df.res)),
                                          P=fmt.p(P.set),`Dispersion P`=""))
  }
  # 8.5 pt (7 pt reads small on the page)
  c(strip.grob(d,"PERMANOVA",sub.rows="Pairwise",plot.mm=100,base.size=8.5),list(tbl=d,pairwise=pw))
}

# model strip drawn under the alpha-diversity and qPCR figures (S1, S3, S8, S9), from `stats`. First experiment:
# sequential ANOVA (time, temperature, interaction) + storage-time contrasts (time-only model, unadjusted) with
# 95% CI. Second experiment: marginal F tests, coefficient (95% CI) per term. dig = decimals of the estimates;
# plot.mm = height of the plot above the strip as saved; base.size = strip font size.
model.strip <- function(.exp,.outcome,dig,plot.mm,base.size) {
  # estimates in the outcome's units: index (2 decimals at this scale is noise, so 1) or log10 copies/g
  fmt.est <- function(est,lo,hi,dig) {
    f <- function(x) { str_replace_all(formatC(x,format="f",digits=dig),"^-","−") }
    if_else(is.na(est),"",str_glue("{f(est)} ({f(lo)} to {f(hi)})"))
  }
  term.lbl <- function(x) {
    x %>% str_replace("^time(Day [0-9]+)$","\\1 − Day 0") %>% str_replace("TRUE$","") %>% recode(!!!term.labels)
  }
  m <- stats$models %>% filter(exp==.exp,outcome==.outcome)
  n <- m %>% filter(!is.na(n)) %>% pull(n) %>% unique()
  tests <- m %>% filter(type=="F test") %>%
    transmute(term,Term=term.lbl(term),`F (df)`=sprintf("%.2f (%s)",F,df),P.F=P)
  if (.exp=="exp1") {
    con <- m %>% filter(type!="F test") %>%
      transmute(Term=paste0("   ",term),`F (df)`="",`Estimate (95% CI)`=fmt.est(estimate,lower,upper,dig),P=fmt.p(P))
    d <- tests %>% transmute(Term,`F (df)`,`Estimate (95% CI)`="",P=fmt.p(P.F)) %>%
      bind_rows(tibble(Term="Storage-time contrasts",`F (df)`="",`Estimate (95% CI)`="",P=""),con)
    sub <- "Storage-time contrasts"
    title <- str_glue("Two-way ANOVA (n = {n})")
  } else {
    coefs <- m %>% filter(type!="F test") %>%
      mutate(parent=if_else(str_detect(term,"^time"),"time",str_remove(term,"TRUE$")))
    # 1-df terms: coefficient on the term's row (same P as its F test); time (2 df): one sub-row per day
    d <- tests %>% left_join(coefs %>% filter(parent!="time") %>% select(term=parent,estimate,lower,upper),by="term") %>%
      transmute(term,Term,`F (df)`,`Estimate (95% CI)`=fmt.est(estimate,lower,upper,dig),P=fmt.p(P.F))
    time.rows <- coefs %>% filter(parent=="time") %>%
      transmute(Term=paste0("   ",term.lbl(term)),`F (df)`="",`Estimate (95% CI)`=fmt.est(estimate,lower,upper,dig),P=fmt.p(P))
    d <- bind_rows(d %>% filter(term=="time"),time.rows,d %>% filter(term!="time")) %>% select(-term)
    sub <- character(0)
    title <- str_glue("Linear model, marginal tests (n = {n})")
  }
  c(strip.grob(d,title,sub.rows=sub,plot.mm=plot.mm,base.size=base.size),list(tbl=d))
}

# ALDEx2 tile charts (S5, S11) and the per-ASV precision chart (S6). Rows = taxa grouped by the paper's
# taxonomy key, cells = log2 CLR shift (blue lower, red higher), outlined cells = flagged (see each figure).
pal.group <- function(Phylum,Family,Order) {
  case_when(Phylum %in% c("Bacteroidetes","Bacteroidota") ~ "Bacteroidota",
            Family=="Lachnospiraceae" ~ "Lachnospiraceae",
            Family %in% c("Ruminococcaceae","Oscillospiraceae") ~ "Oscillospiraceae",
            Order %in% c("Clostridiales","Eubacteriales") ~ "Other Eubacteriales",
            Phylum %in% c("Actinobacteria","Actinomycetota") ~ "Actinomycetota",
            Phylum %in% c("Proteobacteria","Pseudomonadota") ~ "Pseudomonadota",
            TRUE ~ "Other Bacteria") %>%
    factor(levels=c("Bacteroidota","Lachnospiraceae","Oscillospiraceae","Other Eubacteriales",
                    "Actinomycetota","Pseudomonadota","Other Bacteria"))
}
pal.col <- c("Bacteroidota"="#51AB9B","Lachnospiraceae"="#EC9B96","Oscillospiraceae"="#9AAE73",
             "Other Eubacteriales"="#9C854E","Actinomycetota"="#A77097","Pseudomonadota"="#FF4040",
             "Other Bacteria"="grey70")
# 2 significant figures, "not detected" for true zeros
ra.lab <- function(x) {
  lbl <- formatC(signif(x,2),format="fg",digits=2,flag="#") %>% str_remove("\\.$") %>% str_c("%")
  if_else(x==0,"not detected",lbl)
}
# italic species name, upright abundance
row.expr <- function(rows) {
  sp <- str_remove(rows," \\(.*\\)$") %>% str_replace_all("'","\\\\'")
  ra <- str_extract(rows,"\\(.*\\)$")
  parse(text=str_glue("italic('{sp}')~'{ra}'"))
}
temp.unicode <- c("-80C"="−80 °C","-20C"="−20 °C","4C"="4 °C","room temp"="RT")
trt.unicode <- c("75C"="75 °C","UV"="UV","75C+UV"="75 °C\n+ UV","autoclave"="Autoclave",
                 "autoclave+UV"="Autoclave\n+ UV","UV DNA"="UV\n(DNA)")
# one decimal, unicode minus, no "−0.0"
num.lab <- function(x) {
  lbl <- sprintf("%.1f",round(x,1))
  if_else(lbl=="-0.0","0.0",str_replace(lbl,"^-","−"))
}
# d needs row, col, panel, group, value, mark; optional lab = cell text for side columns (value NA there).
# header = header over the row labels.
# blank.panels: column panels drawn without a strip box (S6 side columns have no panel title)
tile.plot <- function(d,title,caption,height,header="Species (relative abundance)",na.fill="grey80",
                      blank.panels=character(0)) {
  grp <- levels(droplevels(d$group))
  pnl <- levels(droplevels(factor(d$panel)))
  # explicit list: elem_list_rect() turns an NA fill into NULL, which inherits the grey again
  strip.bg.x <- map(pnl,~ if (.x %in% blank.panels) { element_blank() } else { element_rect(fill="grey85",colour=NA) })
  if (!"lab" %in% names(d)) {
    d <- d %>% mutate(lab=NA_character_)
  }
  d <- d %>% mutate(lab=coalesce(lab,if_else(is.na(value),NA_character_,num.lab(value))),
                    dark=coalesce(abs(value)>2.5,FALSE))
  ggplot(d,aes(x=col,y=row)) +
    geom_tile(aes(fill=value),color="grey85",linewidth=0.2) +
    geom_tile(data=filter(d,mark %in% TRUE),fill=NA,color="black",linewidth=0.5,width=0.92,height=0.86) +
    # white text on the darkest cells
    geom_text(data=filter(d,!is.na(lab)),aes(label=lab,color=dark),size=2.3) +
    scale_color_manual(values=c("FALSE"="grey20","TRUE"="white"),guide="none") +
    scale_fill_gradient2("log2 shift\n(CLR)",low="#2166AC",mid="white",high="#D6604D",
                         limits=c(-3,3),oob=scales::squish,breaks=-3:3,
                         labels=c("≤ −3","−2","−1","0","1","2","≥ 3"),na.value=na.fill) +
    ggh4x::facet_grid2(rows=vars(group),cols=vars(panel),scales="free",space="free",switch="y",
                       strip=ggh4x::strip_themed(background_y=ggh4x::elem_list_rect(fill=pal.col[grp]),
                                                 background_x=strip.bg.x)) +
    scale_x_discrete(NULL,position="top") +
    scale_y_discrete(NULL,labels=row.expr) +
    labs(title=title,caption=caption,tag=header) +
    theme_bw() +
    theme(panel.grid=element_blank(),strip.placement="outside",
          strip.text.y.left=element_text(angle=0,hjust=1,size=8),
          strip.text.x=element_text(size=8),strip.background.x=element_rect(fill="grey85",color=NA),
          axis.text.y=element_text(size=7.5),axis.text.x=element_text(size=7.5),
          axis.ticks=element_blank(),plot.title=element_text(size=10),plot.title.position="plot",
          plot.caption=element_text(size=7.5,hjust=0),plot.caption.position="plot",
          # header over the species column: sits level with the column labels (~0.53 in from the top)
          plot.tag=element_text(size=8,face="bold",hjust=0),plot.tag.position=c(0.15,1-0.53/height))
}


# corrected qPCR (run) -----------------------------------------------------------
# qPCR columns of phy.tyler, built from the lab's qPCR sheets by data-raw/make_qpcr.R (data/qpcr.csv, data/qpcr_wells.csv):
# copies/g = mean copies per well x dilution factor / stool weight.
# Elution volume varied by sample and was not recorded, so it is not applied
# -> units = copies in 2 µL extract (template per well) per g stool; values approximate.
qpcr.wells.all <- read_csv("data/qpcr_wells.csv",show_col_types=FALSE)
qpcr.blank.max <- qpcr.wells.all %>% filter(str_detect(lab.id,"^EB")) %>%
  group_by(lab.id) %>% summarize(qty=mean(qty)) %>% pull(qty) %>% max()
qpcr.samps <- bind_rows(get.samp(phy1),get.samp(phy2)) %>%
  transmute(sample,lbl=as.character(lbl),experiment) %>%
  left_join(qpcr.samp %>% select(sample,lab.id),by="sample")
qpcr.wells <- qpcr.wells.all %>%
  filter(!is.na(sample)) %>%
  select(lab.id,well,copies.per.g.well) %>%
  inner_join(qpcr.samps,by="lab.id")
qpcr.tbl <- qpcr.samp %>%
  transmute(lab.id,qubit,dilution=qpcr.dilution.factor,weight=qpcr.weight.g,
            qty.mean=qpcr.copies.per.well,copies.per.g=qpcr.copies.per.g) %>%
  filter(!is.na(lab.id)) %>%
  right_join(qpcr.samps,by="lab.id") %>%
  group_by(experiment) %>%
  # log10 fold change vs Day 0 (exp 1: geometric mean of 1A/1B; exp 2: 2A)
  mutate(baseline=exp(mean(log(copies.per.g[lbl %in% c("1A","1B","2A")]))),
         log10.fc=log10(copies.per.g/baseline)) %>%
  ungroup() %>%
  mutate(measured=!is.na(copies.per.g))
stopifnot(!anyDuplicated(qpcr.tbl$sample))


# universal plotting elements (run) ---------------------------------------------

# exp1 nested facets
facetvars1 <- c("xtitle.lbl","temp.lbl","time.lbl")
form1 <- paste(facetvars1,collapse="+") %>% paste(".~",.) %>% as.formula()
# nested facet 1
exp1.panel.striprect.x <- seq_along(facetvars1) %>%
    map(~{
      vars <- facetvars1[1:.x]
      phy1 %>% get.samp() %>% distinct(!!!syms(vars)) %>% arrange(!!!syms(vars)) %>%
        mutate(label=!!sym(vars[.x]),
               level=.x)
    }) %>% bind_rows() %>%
    mutate(rect=map(level,~{
      if (.x==1) {return(element_rect(fill=NA))}
      else {return(element_rect())}
    })) %>% pull(rect)
# nested facet
exp1.facet <- facet_nested(form1, space="free_x",scales="free_x",
                           nest_line=element_line(),
                           labeller=label_parsed,
                           resect=unit(3,"pt"),
                           strip = strip_nested(background_x = exp1.panel.striprect.x),
                           solo_line=TRUE)
# blank version of facet
exp1.facet.blank <- facet_nested(form1, space="free_x",scales="free_x",
                                 labeller=label_parsed,
                                 resect=unit(3,"pt"),
                                 strip = strip_nested(background_x = element_blank(),
                                                      text_x = element_blank()),
                                 solo_line=TRUE)
# facet spacing 1
exp1.panel.spacing.x <- get.samp(phy1) %>% distinct(!!!syms(facetvars1)) %>% arrange(!!!syms(facetvars1)) %>%
  mutate(spacing=case_when(temp.lbl!=lead(temp.lbl) ~ 3.5, TRUE ~ 1.5)) %>%
  slice(-n()) %>% pull(spacing) %>% unit("points")



bar.width <- 0.95



facetvars2 <- c("xtitle.lbl","treatment.lbl","time.lbl")
form2 <- paste(facetvars2,collapse="+") %>% paste(".~",.) %>% as.formula()
exp2.panel.spacing.x <- get.samp(phy2) %>% distinct(!!!syms(facetvars2)) %>% arrange(!!!syms(facetvars2)) %>%
  mutate(spacing=case_when(treatment.lbl!=lead(treatment.lbl) ~ 3.5, TRUE ~ 1.5)) %>%
  slice(-n()) %>% pull(spacing) %>% unit("points")
exp2.panel.striprect.x <- seq_along(facetvars2) %>%
  map(~{
    vars <- facetvars2[1:.x]
    get.samp(phy2) %>% distinct(!!!syms(vars)) %>% arrange(!!!syms(vars)) %>%
      mutate(label=!!sym(vars[.x]),
             level=.x)
  }) %>% bind_rows() %>%
  mutate(rect=map(level,~{
    if (.x==1) {return(element_rect(fill=NA))} 
    else {return(element_rect())}
  })) %>% pull(rect)

exp2.facet <- facet_nested(form2,scales="free_x",space="free_x",
                           nest_line=element_line(),
                           labeller=label_parsed,
                           resect=unit(3,"pt"),
                           strip = strip_nested(background_x = exp2.panel.striprect.x),
                           solo_line=TRUE)



exp2.facet.blank <- facet_nested(form2,scales="free_x",space="free_x",
                                 labeller=label_parsed,
                                 resect=unit(3,"pt"),
                                 strip = strip_nested(background_x = element_blank(),
                                                      text_x = element_blank()),
                                 solo_line=TRUE)

# white backgrounds for all figures; gridlines removed per plot via theme.settings
theme.default <- theme_bw() +
  theme(strip.background = element_rect(fill = "grey85", colour = NA))
theme_set(theme.default)
theme.settings <- list(panel.grid.major = element_blank(),
                       panel.grid.minor = element_blank())


# shared results: statistics -----------------------------------------------------------------------------------
# PERMANOVA + dispersion, pairwise PERMANOVA, alpha-diversity and qPCR models; used by the strips under Figs 2,
# 5, S1-S3, S7-S9 and by the text numbers
stats <- local({
  # same distances and samples as Fig 2/S2 (exp 1, ordered factors) and Fig 5/S5 (exp 2)
  phy1b <- phy1 %>% mutate(time=ordered(time),temp=ordered(temp))
  s1 <- get.samp(phy1b,stats=TRUE) %>% left_join(qpcr.tbl %>% select(sample,copies.per.g),by="sample")
  s2 <- get.samp(phy2,stats=TRUE) %>% left_join(qpcr.tbl %>% select(sample,copies.per.g),by="sample")
  set.seed(1)
  d1 <- list(Horn=calc.distance(phy1b,"horn"),Aitchison=calc.distance(phy1b,~aldex.aitchison(.x)))
  set.seed(1)
  d2 <- list(Horn=calc.distance(phy2,"horn"),Aitchison=calc.distance(phy2,~aldex.aitchison(.x)))
  f1 <- ~temp*time
  f2 <- ~time+heat.75C+uv.sample+heat.autoclave+uv.dna
  terms2 <- c("time","heat.75C","uv.sample","heat.autoclave","uv.dna")
  # PERMANOVA: exp 1 sequential (temp, time, interaction); exp 2 marginal (one factor per treatment)
  perm <- bind_rows(
    imap(d1,~adonis.table(.x,s1,f1,by="terms") %>% mutate(exp="exp1",metric=.y)) %>% list_rbind(),
    imap(d2,~adonis.table(.x,s2,f2,by="margin") %>% mutate(exp="exp2",metric=.y)) %>% list_rbind())
  disp <- bind_rows(
    imap(d1,function(d,m) { map(c("temp","time"),~betadisper.table(d,s1,.x)) %>% list_rbind() %>% mutate(exp="exp1",metric=m) }) %>% list_rbind(),
    imap(d2,function(d,m) { map(terms2,~betadisper.table(d,s2,.x)) %>% list_rbind() %>% mutate(exp="exp2",metric=m) }) %>% list_rbind())
  perm.disp <- perm %>% filter(!term %in% c("Residual","Total")) %>%
    left_join(disp,by=c("exp","metric","term")) %>%
    mutate(resid.R2=perm$R2[match(paste(exp,metric,"Residual"),paste(perm$exp,perm$metric,perm$term))])
  pairwise <- bind_rows(
    imap(d1,function(d,m) {
      bind_rows(pairwise.permanova(d,s1,"time",covars="temp"),
                pairwise.permanova(d,s1,"temp",covars="time")) %>% mutate(exp="exp1",metric=m)
    }) %>% list_rbind(),
    imap(d2,function(d,m) {
      pairwise.permanova(d,s2,"time",covars=terms2[-1]) %>% mutate(exp="exp2",metric=m)
    }) %>% list_rbind())
  # alpha diversity and qPCR: exp 1 sequential ANOVA (time * temp) + time contrasts with 95% CI;
  # exp 2 marginal F tests + treatment coefficients; qPCR excludes 2S-2U (not measured), so UV (DNA) drops out
  s1f <- s1 %>% mutate(time=factor(time,ordered=FALSE),temp=factor(temp,ordered=FALSE),log10.qpcr=log10(copies.per.g))
  s2f <- s2 %>% mutate(log10.qpcr=log10(copies.per.g))
  outcomes <- c(InvSimpson="Inverse Simpson index",log10.qpcr="16S qPCR, log10 copies/g")
  exp1.tests <- imap(outcomes,function(lab,y) {
    fit <- lm(as.formula(paste(y,"~ time * temp")),data=s1f)
    anova(fit) %>% as.data.frame() %>% rownames_to_column("term") %>% filter(term!="Residuals") %>%
      transmute(exp="exp1",outcome=lab,term,df=str_glue("{Df}, {fit$df.residual}"),F=`F value`,P=`Pr(>F)`,n=nobs(fit))
  }) %>% list_rbind()
  exp1.contrasts <- imap(outcomes,function(lab,y) {
    emm <- emmeans(lm(as.formula(paste(y,"~ time")),data=s1f),~time)
    contrast(emm,list("Day 3 − Day 0"=c(-1,1,0,0),"Day 8 − Day 3"=c(0,-1,1,0),"Day 11 − Day 8"=c(0,0,-1,1))) %>%
      summary(infer=TRUE) %>% as_tibble() %>%
      transmute(exp="exp1",outcome=lab,term=as.character(contrast),estimate,lower=lower.CL,upper=upper.CL,P=p.value)
  }) %>% list_rbind()
  exp2.fits <- list(InvSimpson=lm(InvSimpson~time+heat.75C+uv.sample+heat.autoclave+uv.dna,data=s2f),
                    log10.qpcr=lm(log10.qpcr~time+heat.75C+uv.sample+heat.autoclave,data=s2f %>% filter(!is.na(log10.qpcr))))
  exp2.tests <- imap(exp2.fits,function(fit,y) {
    drop1(fit,test="F") %>% as.data.frame() %>% rownames_to_column("term") %>% filter(term!="<none>") %>%
      transmute(exp="exp2",outcome=outcomes[[y]],term,df=str_glue("{Df}, {fit$df.residual}"),F=`F value`,P=`Pr(>F)`,n=nobs(fit))
  }) %>% list_rbind()
  exp2.coefs <- imap(exp2.fits,function(fit,y) {
    broom::tidy(fit,conf.int=TRUE) %>% filter(term!="(Intercept)") %>%
      transmute(exp="exp2",outcome=outcomes[[y]],term,estimate,lower=conf.low,upper=conf.high,P=p.value)
  }) %>% list_rbind()
  models <- bind_rows(exp1.tests %>% mutate(type="F test"),exp1.contrasts %>% mutate(type="Contrast (95% CI)"),
                      exp2.tests %>% mutate(type="F test"),exp2.coefs %>% mutate(type="Coefficient (95% CI)"))
  environment()
})


# shared results: ALDEx2 -------------------------------------------------------------------------------------
# First experiment: GLM (temperature + storage time) on the 24 stored aliquots, per-term omnibus F on every
# Monte Carlo instance; log2 CLR shifts vs Day 0 and vs -80 °C. Second experiment: each treatment vs untreated
# (Welch t on CLR + effect size). Testing is unfiltered; only the charts (S5, S11) are filtered, and every
# species tested goes to Data S1.
aldex <- local({
  level <- "Species"
  # GLM on the 24 stored aliquots (Day 0 has no storage temperature)
  p1 <- phy1 %>% filter(time!="Day 0") %>% prune0() %>% collapse.level(level) %>% prune0()
  s1 <- get.samp(p1) %>% mutate(temp=droplevels(factor(temp,ordered=FALSE)),time=droplevels(factor(time,ordered=FALSE)))
  X1 <- model.matrix(~temp+time,s1)
  set.seed(1)
  x1 <- ALDEx2::aldex.clr(get.otu(p1,as.matrix=TRUE),X1,mc.samples=128,denom="all",verbose=FALSE)
  omni <- aldex.omnibus(x1,X1,c("temp","time"))
  # descriptive log2 shift of each stored day vs Day 0 (mean CLR, all 26 samples)
  pall <- phy1 %>% collapse.level(level) %>% prune0()
  sall <- get.samp(pall)
  set.seed(1)
  xall <- ALDEx2::aldex.clr(get.otu(pall,as.matrix=TRUE),as.character(sall$time),mc.samples=128,denom="all",verbose=FALSE)
  clr.mean <- ALDEx2::getMonteCarloInstances(xall) %>% map(rowMeans) %>% bind_cols() %>% as.matrix()
  rownames(clr.mean) <- taxa_names(pall)
  # collapsed objects are named by their first member ASV, so join the two on the species path
  key <- function(phy) { get.tax(phy) %>% select(all_of(taxranks)) %>% pmap_chr(~paste(c(...),collapse="|")) }
  shift <- map(c("3","8","11"),function(d) {
    rowMeans(clr.mean[,sall$time==paste("Day",d),drop=FALSE])-rowMeans(clr.mean[,sall$time=="Day 0",drop=FALSE])
  }) %>% set_names(paste0("shift.day",c("3","8","11"))) %>% as_tibble() %>%
    mutate(key=key(pall)) %>%
    inner_join(tibble(taxon=taxa_names(p1),key=key(p1)),by="key") %>% select(-key)
  mean.pct <- get.otu.melt(p1,filter.zero=FALSE) %>% group_by(taxon=otu) %>% summarize(mean.pct=100*mean(pctseqs))
  res <- omni %>% pivot_wider(names_from=term,values_from=c(R2,ep,eBH)) %>%
    left_join(shift,by="taxon") %>% left_join(mean.pct,by="taxon") %>%
    left_join(get.tax(p1) %>% transmute(taxon=otu,label=taxon.label(.,level),Phylum,Family),by="taxon") %>%
    arrange(eBH_time)
  # temperature shift vs -80 °C (mean CLR over the Monte Carlo instances, stored aliquots)
  clr1 <- ALDEx2::getMonteCarloInstances(x1) %>% map(rowMeans) %>% bind_cols() %>% as.matrix()
  rownames(clr1) <- taxa_names(p1)
  temps <- levels(s1$temp)
  ref <- "-80C"
  tshift <- map(setdiff(temps,ref),function(t) {
    rowMeans(clr1[,s1$temp==t,drop=FALSE])-rowMeans(clr1[,s1$temp==ref,drop=FALSE])
  }) %>% set_names(paste0("shift.",setdiff(temps,ref))) %>% as_tibble() %>% mutate(taxon=taxa_names(p1))
  data.exp1 <- res %>% left_join(tshift,by="taxon") %>%
    left_join(get.tax(p1) %>% transmute(taxon=otu,Order),by="taxon")
  # second experiment: each treatment vs untreated
  phy2t <- phy2 %>% mutate(treatment=as.character(treatment))
  trts <- c("75C","UV","75C+UV","autoclave","autoclave+UV","UV DNA")
  data.exp2 <- map(trts,~aldex.two.group(phy2t,"treatment","none",.x)) %>% list_rbind()
  environment()
})


# shared results: precision of duplicate aliquots, first experiment -----------------------------------------
# Duplicate-pair CV vs abundance (LOQ30), per-ASV storage change vs duplicate-aliquot noise, and the share of
# each ASV's variance explained by temperature and day; used by S6
precision <- local({
  low.yield <- qpcr.tbl %>% filter(experiment==1,!is.na(qubit),qubit<9) %>% pull(lbl)
  counts <- t(get.otu(phy1,as.matrix=TRUE))  # samples x ASVs
  samp <- get.samp(phy1) %>%
    mutate(lbl=as.character(lbl),cond=if_else(time=="Day 0","baseline",paste(temp,time)),stored=time!="Day 0",
           low.yield=lbl %in% low.yield,temp=factor(temp,ordered=FALSE),time=factor(time,ordered=FALSE))
  stopifnot(identical(samp$sample,rownames(counts)))
  tax <- get.tax(phy1) %>% mutate(label=taxon.label(.,"ASV"))
  # LOQ30: abundance where duplicate-pair CV falls to 30% (loess over 20 rarefactions to the minimum depth)
  set.seed(1)
  depth <- min(rowSums(counts))
  rarefy.once <- function(m) {
    t(apply(m,1,function(x) { tabulate(sample(rep(seq_along(x),x),depth),nbins=length(x)) })) %>% `dimnames<-`(dimnames(m))
  }
  pair.cv <- function(r) {
    r %>% as.data.frame() %>% rownames_to_column("sample") %>% pivot_longer(-sample,names_to="asv",values_to="n") %>%
      left_join(samp %>% select(sample,cond),by="sample") %>%
      group_by(asv,cond) %>% summarize(m=mean(n),s=sd(n),one.side=sum(n>0)==1,.groups="drop") %>%
      filter(m>0) %>% group_by(asv) %>%
      summarize(dup.cv=mean(s/m),dup.mean=mean(m),n.pairs=n(),frac.one.side=mean(one.side),.groups="drop")
  }
  rares <- map(1:20,~rarefy.once(counts))
  # ceiling = seen in only one aliquot of most of its pairs (CV pinned at sqrt 2): presence/absence, not variability
  cv <- map(rares,pair.cv) %>% bind_rows() %>% group_by(asv) %>%
    summarize(across(c(dup.cv,dup.mean,n.pairs,frac.one.side),~mean(.x,na.rm=TRUE)),.groups="drop") %>%
    mutate(ceiling=frac.one.side>0.5)
  fit <- loess(dup.cv~log10(dup.mean),data=filter(cv,n.pairs>=3),span=0.5)
  grid <- tibble(dup.mean=10^seq(0,log10(max(cv$dup.mean)),length.out=2000)) %>% mutate(fit=predict(fit,newdata=.))
  loq30 <- grid %>% filter(fit<=0.3) %>% slice(1) %>% pull(dup.mean)
  tot.mean <- map(rares,colMeans) %>% reduce(`+`)/20
  above <- names(tot.mean)[tot.mean>=loq30]
  # ALDEx2 CLR (log2), all 26 samples
  set.seed(1)
  x <- ALDEx2::aldex.clr(t(counts),conds=rep("all",nrow(counts)),mc.samples=128,denom="all",verbose=FALSE)
  inst <- ALDEx2::getMonteCarloInstances(x)
  mc.clr <- map(1:128,function(k) { do.call(rbind,map(inst,~.x[,k])) })
  clr.mean <- reduce(mc.clr,`+`)/128
  # duplicate-pair noise: var(a - b) = 2 sigma^2; storage deviation (pair mean - baseline pair mean) outside +/- 1.96 sigma
  base <- colMeans(clr.mean[samp$cond=="baseline",,drop=FALSE])
  pairs <- samp %>% group_by(cond) %>% filter(n()==2) %>% arrange(sample,.by_group=TRUE) %>% summarize(a=sample[1],b=sample[2])
  sigma <- sqrt(colMeans((clr.mean[pairs$a,,drop=FALSE]-clr.mean[pairs$b,,drop=FALSE])^2)/2)
  dev <- samp %>% filter(stored) %>% select(sample,cond) %>%
    { bind_cols(.,as_tibble(sweep(clr.mean[.$sample,above,drop=FALSE],2,base[above]))) } %>%
    pivot_longer(all_of(above),names_to="asv",values_to="log2.dev") %>%
    group_by(asv,cond) %>% summarize(log2.dev=mean(log2.dev),.groups="drop") %>%
    mutate(outside=abs(log2.dev)>1.96*sigma[asv])
  n.out <- dev %>% group_by(asv) %>% summarize(n.out=sum(outside))
  # variance partition per MC instance on stored aliquots (additive temp + day, type II), averaged; BH over above-LOQ ASVs
  vp.inst <- function(l,keep) {
    s <- samp %>% filter(stored,keep) %>% droplevels()
    y <- scale(l[s$sample,,drop=FALSE],scale=FALSE)
    rss <- function(f) { X <- model.matrix(f,s); colSums((y-X%*%qr.coef(qr(X),y))^2) }
    full <- rss(~temp+time); no.temp <- rss(~time); no.time <- rss(~temp)
    ss.tot <- colSums(y^2)
    df.res <- nrow(s)-ncol(model.matrix(~temp+time,s))
    df.temp <- nlevels(s$temp)-1
    df.time <- nlevels(s$time)-1
    tibble(asv=colnames(y),r2.temp=(no.temp-full)/ss.tot,r2.time=(no.time-full)/ss.tot,
           p.temp=pf(((no.temp-full)/df.temp)/(full/df.res),df.temp,df.res,lower.tail=FALSE),
           p.time=pf(((no.time-full)/df.time)/(full/df.res),df.time,df.res,lower.tail=FALSE))
  }
  run.vp <- function(keep.fun,set) {
    map(mc.clr,~vp.inst(.x,keep.fun(samp))) %>% bind_rows() %>% group_by(asv) %>%
      summarize(across(everything(),mean),.groups="drop") %>% filter(asv %in% above) %>%
      mutate(p.temp.bh=p.adjust(p.temp,"BH"),p.time.bh=p.adjust(p.time,"BH"),set=set)
  }
  vp <- bind_rows(run.vp(function(s) { rep(TRUE,nrow(s)) },"all"),
                  run.vp(function(s) { !s$low.yield },"no.low.yield"))
  res <- vp %>% pivot_wider(id_cols=asv,names_from=set,values_from=c(r2.temp,r2.time,p.temp.bh,p.time.bh)) %>%
    left_join(n.out,by="asv") %>%
    left_join(tax %>% select(asv=otu,label),by="asv") %>%
    mutate(pct=100*tot.mean[asv]/depth,sigma=sigma[asv]) %>%
    arrange(desc(pct))
  environment()
})


# Fig 1: first experiment, composition and Horn distance to baseline -----------------------------------------

fig.1 <- local({

  phy1a <- phy1 %>%
    mutate(x=as.numeric(lbl),
           dist=dist_horn,
           baseline=lbl=="1A")
  otu1a <- phy1a %>% get.otu.melt()
  s1a <- phy1a %>% get.samp()
  
  g1a.tax <- ggplot(otu1a) +
    geom_taxonomy(aes(x=lbl,y=pctseqs,fill=otu,label=Species),width=bar.width,label.split=TRUE) +
    geom_col(data=filter(s1a,lbl=="1A"),aes(x=lbl,y=1,color="baseline sample (1A)"),
             linewidth=1,linetype="longdash",fill=NA,width=bar.width,
             show.legend = FALSE) +
    scale_y_continuous("Relative abundance",
                       expand=FALSE,labels=scales::label_percent()) +
    scale_x_discrete(name="Sample",expand=expansion(add = 0.5)) + 
    scale_color_manual(name="Sample Comparison",values=c("baseline sample (1A)"="red")) +
    scale_fill_taxonomy(name="Bacterial Taxa",data=otu1a,tax.palette=pal,fill=otu) +
    xlab("Sample") +
    exp1.facet.blank +
    theme(!!!theme.settings,
          axis.text.y=element_blank(),axis.ticks.y=element_blank(),
          legend.key.size = unit(0.85,"lines"),
          strip.clip="on",
          panel.spacing.x = exp1.panel.spacing.x)
  
  dtext1 <- s1a %>% filter(sample=="1A") %>%
    mutate(label="italic('(baseline sample)')",
           x=1,y=0.5)
  dtext1.layer <- list(geom_text(data=dtext1,
                                 aes(x=x,y=y,label=label),
                                 color="#616161",
                                 # color="dark gray"
                                 parse=TRUE,size=3,angle=90,hjust=0.5,
                                 lineheight=0.75))
  g1a.dist <- ggplot(s1a) +
    expand_limits(y=1) +
    geom_col(aes(x=lbl,y=dist),fill="steelblue",width=bar.width) +
    geom_text(aes(x=lbl,y=dist,label=pretty_number(dist),color=baseline),
              vjust=-0.2,size=3,show.legend = FALSE) +
    dtext1.layer +
    scale_y_continuous(name="Distance\n(from baseline)",
                       expand=expansion(mult=c(0.03,0.05)))  +
    scale_color_manual(values=c("TRUE"="red","FALSE"="black")) +
    xlab("Sample") +
    exp1.facet +
    theme(!!!theme.settings,
          panel.spacing.x = exp1.panel.spacing.x)
  
  g <- gg.stack2(g1a.dist,g1a.tax,heights=c(1,3))
  width <- 14
  height <- 7
  units <- "in"
  environment()
})


# Fig 2: first experiment, PCoA of Morisita-Horn distances + PERMANOVA strip --------------------------------

fig.2 <- local({
  phy1b <- phy1 %>%
    mutate(storage=days!=0,
           time=ordered(time),
           temp=ordered(temp),
           temp.lbl=ordered(temp.lbl),
           time.lbl=ordered(time.lbl))
  dist1 <- calc.distance(phy1b,"horn")
  pc <- pcoa.axes(phy1b,dist1)
  temps <- levels(pc$ord$data$temp.lbl)
  g.pcoa <- plot.pcoa.key(pc,"temp.lbl","Storage temperature\n(color + shape)",
                          colors=set_names(viridisLite::viridis(length(temps)),temps),
                          shapes=set_names(21:25,temps),
                          sizes=set_names(c(1.5,2.6,3.7,4.8),levels(pc$ord$data$time)))
  strip <- pcoa.strip("exp1","Horn")
  g <- patchwork::wrap_plots(g.pcoa,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 130
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig 3: first experiment, ASV-level comparison with baseline, selected samples -----------------------------

fig.3 <- local({
  # Day 11 = 1Z (normal DNA yield) rather than its duplicate 1Y (low yield); 1Y shown in S4
  samples.compare <- c("1B","1U","1X","1Z")
  g <- make.step2(samples.compare,dist=dist_horn,phy=phy1) +
    exp1.facet
  width <- 12
  height <- 3.5
  units <- "in"
  environment()
})


# Fig 4: second experiment, composition and Horn distance to baseline ----------------------------------------

fig.4 <- local({
  phy2a <- phy2 %>%
    mutate(x=as.numeric(lbl),
           baseline=lbl=="1A",
           dist=dist_2A)
  s2a <- get.samp(phy2a,stats=TRUE) %>%
    left_join(qpcr.tbl %>% select(sample,qubit),by="sample")
  otu2a <- get.otu.melt(phy2a)
  # sample label + final read count; the legend names the low-template samples and points to Table S1
  x.labels <- s2a %>%
    mutate(reads=scales::label_number(accuracy=0.1,scale_cut=scales::cut_short_scale(),drop0trailing=TRUE)(nseqs),
           x.lbl=str_glue("{lbl}\n{reads}")) %>%
    select(lbl,x.lbl) %>% deframe()
  
  g2a.tax <- ggplot(otu2a) +
    geom_taxonomy(aes(x=lbl,y=pctseqs,label=Species,fill=otu),
                  tax.palette=pal,label.split=TRUE,fontsize=3,width=bar.width) +
    geom_col(data=filter(s2a,lbl=="2A"),aes(x=lbl,y=1,color="baseline sample (2A)"),
             linewidth=1,linetype="longdash",fill=NA,width=bar.width,
             show.legend = FALSE) +
    scale_x_discrete("Sample (final read count)",labels=x.labels,expand=expansion(add=0.5)) +
    scale_y_continuous("Bacterial Composition\nRelative abundance",expand=FALSE) +
    scale_color_manual("Sample Comparison",values=c("baseline sample (2A)"="red")) +
    scale_fill_taxonomy(name="Bacterial taxa",data=otu2a,fill=otu,tax.palette=pal) +
    exp2.facet.blank +
    theme(!!!theme.settings,
          legend.key.size = unit(0.85,"lines"),
          panel.spacing.x = exp2.panel.spacing.x,
          axis.text.y=element_blank(),
          axis.ticks=element_blank())
  # g2a.tax
  dtext2 <- s2a %>% filter(lbl=="2A") %>%
    mutate(label="italic('(baseline sample)')",
           x=1,y=0.5)
  dtext2.layer <- list(geom_text(data=dtext2,
                                 aes(x=x,y=y,label=label),
                                 color="#616161",
                                 parse=TRUE,size=3,angle=90,hjust=0.5,
                                 lineheight=0.75))
  # need this to adjust alignment when close to top border
  vjust_top <- function(y, vjust_lo=-0.2, vjust_hi=0.5, threshold=0.94, ymax=1) {
    smoothstep <- function(t) t^2 * (3 - 2*t)
    t <- pmin(pmax((y - threshold) / (ymax - threshold), 0), 1)
    vjust_lo + smoothstep(t) * (vjust_hi - vjust_lo)
  }
  # grey band = range of Horn distance to baseline across all exp-1 storage conditions (0 to max),
  # so exp-2 treatment effects can be read on the same scale as storage effects
  exp1.max <- phy1 %>% get.samp() %>% filter(!baseline) %>% pull(dist_horn) %>% max()
  g2a.dist <- ggplot(s2a) +
    geom_rect(data=tibble(band="First-experiment storage range\n(Day 3–11, all temperatures)"),
              aes(xmin=-Inf,xmax=Inf,ymin=0,ymax=exp1.max,fill=band)) +
    scale_fill_manual(NULL,values="grey85") +
    geom_col(aes(x=lbl,y=dist),fill="steelblue",width=bar.width) +
    # geom_text(aes(x=lbl,y=dist,label=pretty_number(dist),color=baseline),
    #           vjust=1,size=3,show.legend = FALSE) +
    geom_text(aes(x=lbl,y=dist,label=pretty_number(dist),color=baseline,
                  vjust=vjust_top(dist)),
              size=3,show.legend = FALSE) +
    dtext2.layer +
    scale_y_continuous(name="Distance\n(from baseline)",
                       expand=expansion(mult=c(0.03,0.05)))  +
    scale_color_manual(values=c("TRUE"="red","FALSE"="black")) +
    xlab("Sample") +
    exp2.facet +
    theme(!!!theme.settings,
          panel.spacing.x = exp2.panel.spacing.x) 
  # g2a.dist
  g <- gg.stack2(g2a.dist,g2a.tax,heights=c(1,3))
  width <- 12
  height <- 7
  units <- "in"
  environment()
})


# Fig 5: second experiment, PCoA of Morisita-Horn distances + PERMANOVA strip -------------------------------

fig.5 <- local({
  phy2b <- phy2 %>% mutate(time=ordered(time))
  dist2 <- calc.distance(phy2b,"horn")
  pc <- pcoa.axes(phy2b,dist2)
  trts <- levels(pc$ord$data$treatment.lbl)
  # manuscript palette: scale_*_brewer(type="qual",palette=3) = Paired
  g.pcoa <- plot.pcoa.key(pc,"treatment.lbl","Treatment\n(color + shape)",
                          colors=set_names(RColorBrewer::brewer.pal(length(trts),"Paired"),trts),
                          shapes=set_names(c(21,22,23,24,23,24,25),trts),
                          sizes=set_names(c(1.8,3.1,4.4),levels(pc$ord$data$time)),
                          time.title="Open storage time\n(point size)")
  strip <- pcoa.strip("exp2","Horn")
  g <- patchwork::wrap_plots(g.pcoa,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 130
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig 6: second experiment, ASV-level comparison with baseline, selected samples ----------------------------

fig.6 <- local({
  # day 9 samples
  samples <- c("2I", "2U", "2C", "2F", "2O")
  # ymax 10: exp-2 unique-ASV brackets reach ~0.5 (autoclaved samples) and need headroom
  g <- make.step2(samples,phy=phy2,dist=dist_2A,ymax=10) + exp2.facet
  width <- 20
  height <- 4
  units <- "in"
  environment()
})


# Fig S1: first experiment, inverse Simpson index + ANOVA strip ---------------------------------------------

fig.s1 <- local({
  s1 <- phy1 %>% get.samp(stats=TRUE)
  g.invsimpson <- ggplot(s1,aes(x=lbl,y=InvSimpson)) +
    geom_col(fill="steelblue",width=bar.width) +
    exp1.facet +
    theme(!!!theme.settings,
          panel.spacing.x = exp1.panel.spacing.x) +
    ggplot2::labs(x="Sample",
                  y="Inverse Simpson index")
  # saved 254 mm wide (shrinks on the page), so a larger strip font
  strip <- model.strip("exp1","Inverse Simpson index",dig=1,plot.mm=140,base.size=10)
  g <- patchwork::wrap_plots(g.invsimpson,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 254
  height <- 140*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S2: first experiment, PCoA of Aitchison distances + PERMANOVA strip -----------------------------------

fig.s2 <- local({
  phy1b <- phy1 %>%
    mutate(storage=days!=0,
           time=ordered(time),
           temp=ordered(temp),
           temp.lbl=ordered(temp.lbl),
           time.lbl=ordered(time.lbl))
  set.seed(1)
  dist1.ait <- calc.distance(phy1b,~aldex.aitchison(.x))
  pc <- pcoa.axes(phy1b,dist1.ait)
  temps <- levels(pc$ord$data$temp.lbl)
  g.pcoa <- plot.pcoa.key(pc,"temp.lbl","Storage temperature\n(color + shape)",
                          colors=set_names(viridisLite::viridis(length(temps)),temps),
                          shapes=set_names(21:25,temps),
                          sizes=set_names(c(1.5,2.6,3.7,4.8),levels(pc$ord$data$time)))
  strip <- pcoa.strip("exp1","Aitchison")
  g <- patchwork::wrap_plots(g.pcoa,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 130
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S3: first experiment, 16S qPCR + ANOVA strip ---------------------------------------------------------
# bars = mean of triplicate wells, dots = individual wells, number = log10 fold change vs Day 0.
# Fill = extract DNA yield (Qubit): bar height contains yield, so it is not independent evidence of loss.

fig.s3 <- local({
  s1b <- get.samp(phy1) %>%
    mutate(lbl=as.character(lbl)) %>%
    left_join(qpcr.tbl %>% select(sample,qubit,copies.per.g,log10.fc),by="sample") %>%
    mutate(low.yield=qubit<9,
           fc.lbl=if_else(lbl %in% c("1A","1B"),"",
                          sprintf("%+.1f",log10.fc) %>% str_replace("^[+-]0[.]0$","0.0") %>% str_replace("-","\u2212")))
  # 3 wells per aliquot, dodged left/centre/right within the bar (deterministic, no jitter)
  w1 <- qpcr.wells %>%
    filter(experiment==1) %>%
    group_by(lbl) %>% arrange(well,.by_group=TRUE) %>%
    mutate(pos=factor(row_number())) %>% ungroup() %>%
    left_join(get.samp(phy1) %>% mutate(lbl=as.character(lbl)) %>% select(-experiment),by="lbl")
  g.qpcr <- ggplot(s1b,aes(x=lbl,y=copies.per.g)) +
    geom_col(aes(fill=low.yield),width=bar.width) +
    geom_point(data=w1,aes(y=copies.per.g.well,group=pos),position=position_dodge(width=0.5),
               shape=21,size=0.9,stroke=0.3,fill="white",color="grey15") +
    # rotated so neighbouring labels don't collide; white on dark bars, dark on light (low-yield) bars
    geom_text(aes(y=0,label=fc.lbl,color=low.yield),angle=90,hjust=-0.15,size=7/.pt,show.legend=FALSE) +
    scale_color_manual(values=c("FALSE"="white","TRUE"="grey15")) +
    scale_fill_manual("Extract DNA\n(Qubit, fluorometric)",values=c("FALSE"="steelblue","TRUE"="#B9D1E6"),
                      labels=c("FALSE"="9 ng/\u00b5L or more","TRUE"="under 9 ng/\u00b5L (low yield)")) +
    exp1.facet +
    # epsilon 1e4 to match S9; explicit breaks avoid mislabelled default ticks
    scale_y_continuous("Total bacterial load: 16S qPCR\n(copies per 2 µL extract per g)",trans=log_epsilon_trans(1e4),
                       breaks=c(0,10^(4:10)),labels=pretty_power10) +
    theme_bw(base_size=8) +
    # theme_bw() replaces theme.default: restore its borderless grey strips
    theme(strip.background=element_rect(fill="grey85",colour=NA)) +
    theme(!!!theme.settings,
          panel.spacing.x=exp1.panel.spacing.x,
          legend.position="bottom",
          legend.title=element_text(size=7),
          legend.text=element_text(size=7),
          legend.key.size=unit(8,"pt")) +
    ggplot2::labs(x="Sample")
  strip <- model.strip("exp1","16S qPCR, log10 copies/g",dig=2,plot.mm=100,base.size=8.5)
  g <- patchwork::wrap_plots(g.qpcr,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 180
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S4: first experiment, ASV-level comparison with baseline, all samples ---------------------------------

fig.s4 <- local({
  samples.compare.all <- phy1 %>% get.samp() %>% pull(lbl)
  form1 <- letter ~ xtitle.lbl + temp.lbl + time.lbl
  # strips, in layer order: temperature (5), day (13), sample letter (26). The overall
  # "Storage Temperature / Storage Time" label is a plot title now, not a blanked top facet layer
  blanks <- 19:44
  background_x <- rep(list(element_rect()),44)
  text_x <- rep(list(element_text()),44)
  # remove A/B
  background_x[blanks] <- rep(list(element_blank()),length(blanks))
  # a near-zero, undrawn text instead of element_blank(): a blank layer still got a full strip height (0.68 cm),
  # leaving a gap between strips and panels; this one is 0.03 cm
  text_x[blanks] <- rep(list(element_text(size=0.5,colour=NA,margin=margin(0,0,0,0))),length(blanks))
  design <- "
    ABCDEFGH
    ##IJKLMN
    ##OPQRST
    ##UVWXYZ
  "
  g <- make.step2(samples.compare.all,dist=dist_horn,phy=phy1) +
    facet_manual_nested(. ~ temp.lbl + time.lbl + letter, skip=2,
                 design=design,
                 labeller=label_parsed,
                 trim_blank = F,
                 # size="variable": each strip layer sized by its own text (needed for the near-zero letter layer)
                 strip=strip_nested(background_x = background_x,
                                    text_x = text_x,
                                    size = "variable")) +
    ggtitle("Storage Temperature / Storage Time") +
    theme(plot.title=element_text(size=rel(0.8),hjust=0.5),plot.title.position="panel")
  width <- 22
  height <- 14
  units <- "in"
  environment()
})


# Fig S5: first experiment, ALDEx2 chart ------------------------------------------------------------------------
# species with BH-adjusted P < 0.05 for storage time or temperature in the ALDEx2 GLM (outlined = BH < 0.05 for
# that factor); cells = log2 CLR shift vs Day 0 or vs -80 °C

fig.s5 <- local({
  data.exp1 <- aldex$data.exp1
  temps <- aldex$temps
  ref <- aldex$ref
  hits1 <- data.exp1 %>% filter(eBH_time<0.05 | eBH_temp<0.05)
  d1 <- hits1 %>%
    mutate(group=pal.group(Phylum,Family,Order),row=str_glue("{label} ({ra.lab(mean.pct)})")) %>%
    select(taxon,row,group,mean.pct,eBH_time,eBH_temp,starts_with("shift.")) %>%
    pivot_longer(starts_with("shift."),names_to="col",values_to="value") %>%
    mutate(col=str_remove(col,"^shift\\."),
           panel=if_else(str_detect(col,"^day"),"Storage time (vs Day 0)","Temperature (vs −80 °C)"),
           mark=if_else(str_detect(col,"^day"),eBH_time<0.05,eBH_temp<0.05),
           col=if_else(str_detect(col,"^day"),str_replace(col,"day","Day "),temp.unicode[col]),
           col=factor(col,levels=c("Day 3","Day 8","Day 11",temp.unicode[setdiff(temps,ref)])),
           row=fct_reorder(row,mean.pct))
  cap1 <- str_glue("Not all taxa shown: {nrow(hits1)} of {nrow(data.exp1)} species tested, those with BH-adjusted P < 0.05 ",
                   "for storage time ({sum(hits1$eBH_time<0.05)}) or temperature ({sum(hits1$eBH_temp<0.05)}) ",
                   "in the ALDEx2 GLM (outlined = BH < 0.05 for that factor).\n",
                   "Cells: log2 CLR shift vs Day 0 or vs −80 °C; color capped at ±3. ",
                   "In parentheses: mean relative abundance in the stored aliquots. All species: Supplementary Data 1.")
  height <- 0.2*n_distinct(d1$row)+1.3
  g <- tile.plot(d1,NULL,NULL,height)
  width <- 8.5
  units <- "in"
  environment()
})


# Fig S6: first experiment, per-ASV storage change vs duplicate-aliquot noise -------------------------------
# A = duplicate-pair CV vs abundance with LOQ30; B = tiles in the ALDEx2-chart style: log2 CLR change of each
# aliquot-pair mean from Day 0, outlined when outside the 95% duplicate-noise band; side columns = noise
# half-width and the share of each ASV's variance explained by temperature and day (R²).

fig.s6 <- local({
  e3 <- precision
  gA <- ggplot(e3$cv,aes(dup.mean,100*dup.cv)) +
    geom_point(aes(shape=ceiling,color=ceiling),alpha=0.5,size=1.2) +
    geom_line(data=filter(e3$grid,!is.na(fit)),aes(dup.mean,100*fit),inherit.aes=FALSE,linewidth=0.8) +
    # 30% line + its label in the same dark grey as the LOQ line
    geom_hline(yintercept=30,linetype="dotted",color="grey40") +
    annotate("text",x=0,y=30,label="30%",hjust=0.2,vjust=-0.4,size=2.6,color="grey40") +
    geom_vline(xintercept=e3$loq30,linetype="dashed",color="grey40") +
    annotate("text",x=e3$loq30/1.15,y=135,hjust=1,size=2.6,
             label=str_glue("LOQ: CV falls to 30% at {round(e3$loq30)} reads\n({length(e3$above)} ASVs above)")) +
    # x on log_epsilon (epsilon 10: room for the 10-1,000 range and the LOQ; counts from 0.5);
    # y from 0 (the floor of a CV) to the 141% ceiling of a duplicate pair
    scale_x_continuous(trans=log_epsilon_trans(10),breaks=c(0,10^(1:4)),labels=scales::label_comma(accuracy=1)) +
    scale_y_continuous(limits=c(0,NA),breaks=c(0,50,100,141),expand=expansion(mult=c(0,0.04))) +
    scale_shape_manual(NULL,values=c("FALSE"=16,"TRUE"=4),
                       labels=c("FALSE"="measured in both aliquots","TRUE"="seen in one aliquot only\n(CV pinned at 141%)")) +
    scale_color_manual(NULL,values=c("FALSE"="steelblue","TRUE"="grey60"),
                       labels=c("FALSE"="measured in both aliquots","TRUE"="seen in one aliquot only\n(CV pinned at 141%)")) +
    labs(x=str_glue("Mean rarefied count per aliquot (depth {scales::comma(e3$depth)})"),y="Duplicate-pair CV (%)",
         title="A") +
    theme_bw(base_size=9) +
    # legend inside, top right (empty above the low CVs right of the LOQ line); saves the legend row
    theme(panel.grid=element_blank(),plot.title=element_text(size=10),plot.title.position="plot",
          legend.position="inside",legend.position.inside=c(0.995,0.985),legend.justification=c(1,1),
          legend.background=element_rect(fill=alpha("white",0.85),colour=NA),
          legend.text=element_text(size=7.5),legend.key.size=unit(9,"pt"),legend.margin=margin(2,4,2,4))
  tax <- get.tax(phy1) %>% transmute(asv=otu,Phylum,Family,Order)
  res <- e3$res
  d <- e3$dev %>%
    mutate(day=str_extract(cond,"Day \\d+$"),temp=str_remove(cond," Day \\d+$")) %>%
    left_join(res %>% select(asv,label,pct),by="asv") %>%
    left_join(tax,by="asv") %>%
    mutate(group=pal.group(Phylum,Family,Order),
           panel=as.character(temp.unicode[temp]),
           col=str_replace(day," ","\n"),value=log2.dev,mark=outside,
           row=str_glue("{label} ({ra.lab(pct)})"))
  # side columns: 95% noise half-width (1.96 sigma), R² temperature and R² day (outlined = BH < 0.05)
  side <- res %>% left_join(tax,by="asv") %>%
    transmute(asv,group=pal.group(Phylum,Family,Order),row=str_glue("{label} ({ra.lab(pct)})"),
              noise=sprintf("±%.1f",1.96*sigma),
              temp=sprintf("%.2f",r2.temp_all),mark.temp=p.temp.bh_all<0.05,
              day=sprintf("%.2f",r2.time_all),mark.day=p.time.bh_all<0.05)
  side.long <- bind_rows(
    side %>% transmute(asv,group,row,panel=" ",col="±95%\nnoise",lab=noise,mark=FALSE),
    side %>% transmute(asv,group,row,panel=" ",col="R²\ntemp",lab=temp,mark=mark.temp),
    side %>% transmute(asv,group,row,panel=" ",col="R²\nday",lab=day,mark=mark.day)) %>%
    mutate(value=NA_real_)
  temps <- unname(temp.unicode)
  dB <- bind_rows(d %>% select(asv,group,row,panel,col,value,mark),side.long) %>%
    left_join(res %>% select(asv,pct),by="asv") %>%
    mutate(panel=factor(panel,levels=c(temps," ")),
           col=factor(col,levels=c("Day\n3","Day\n8","Day\n11","±95%\nnoise","R²\ntemp","R²\nday")),
           row=fct_reorder(row,pct))
  n.out <- sum(d$mark)
  capB <- str_glue("The {length(e3$above)} ASVs above the LOQ (of {nrow(e3$cv)} ASVs; {round(100*sum(e3$tot.mean[e3$above])/e3$depth)}% of reads). ",
                   "Cells: log2 CLR change of the aliquot-pair mean from Day 0\n(columns = storage day); color capped at ±3. ",
                   "Outlined: outside the 95% band expected from duplicate-aliquot noise ({n.out} of {nrow(d)} cells).\n",
                   "R²: share of the ASV's CLR variance among the 24 stored aliquots explained by temperature or day ",
                   "(outlined = BH-adjusted P < 0.05;\nexpected by chance about 0.13 and 0.09).")
  # footnote text lives in the Supp Figures.qmd caption; capB holds it
  hB <- 0.2*n_distinct(dB$row)+1.5
  gB <- tile.plot(dB,"B",NULL,hB,
                            header="ASV (relative abundance)",na.fill="grey95",blank.panels=" ")
  hA <- 2.8
  # wrap_elements(): A keeps its own left edge and axis spacing; aligning its panel with B's heatmap
  # made A narrow and pushed its axis title far left.  A's right edge ends near the right edge
  # of B's last tile column (widths found by eye: c(0.885, 0.115) left A short; patchwork aligns the nested row)
  rowA <- patchwork::wrap_plots(patchwork::wrap_elements(full=gA),patchwork::plot_spacer(),widths=c(0.965,0.035))
  g <- patchwork::wrap_plots(rowA,gB,ncol=1,heights=c(hA,hB))
  height <- hA+hB
  cli::cli_inform("E3: {length(e3$above)} ASVs, {n.out}/{nrow(d)} cells outside noise; R² day BH<0.05: {sum(side$mark.day)}, temp: {sum(side$mark.temp)}")
  width <- 9.5
  units <- "in"
  environment()
})


# Fig S7: second experiment, PCoA of Aitchison distances + PERMANOVA strip ----------------------------------

fig.s7 <- local({
  phy2b <- phy2 %>% mutate(time=ordered(time))
  set.seed(1)
  dist2.ait <- calc.distance(phy2b,~aldex.aitchison(.x))
  pc <- pcoa.axes(phy2b,dist2.ait)
  trts <- levels(pc$ord$data$treatment.lbl)
  g.pcoa <- plot.pcoa.key(pc,"treatment.lbl","Treatment\n(color + shape)",
                          colors=set_names(RColorBrewer::brewer.pal(length(trts),"Paired"),trts),
                          shapes=set_names(c(21,22,23,24,23,24,25),trts),
                          sizes=set_names(c(1.8,3.1,4.4),levels(pc$ord$data$time)),
                          time.title="Open storage time\n(point size)")
  strip <- pcoa.strip("exp2","Aitchison")
  g <- patchwork::wrap_plots(g.pcoa,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 130
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S8: second experiment, inverse Simpson index + linear-model strip -------------------------------------

fig.s8 <- local({
  s2 <- phy2 %>% get.samp(stats=TRUE)
  g.invsimpson <- ggplot(s2,aes(x=lbl,y=InvSimpson)) +
    geom_col(fill="steelblue",width=bar.width) +
    exp2.facet +
    theme(!!!theme.settings,
          panel.spacing.x = exp2.panel.spacing.x) +
    ggplot2::labs(x="Sample",
                  y="Inverse Simpson index")
  # saved 254 mm wide (shrinks on the page), so a larger strip font
  strip <- model.strip("exp2","Inverse Simpson index",dig=1,plot.mm=140,base.size=10)
  g <- patchwork::wrap_plots(g.invsimpson,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 254
  height <- 140*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S9: second experiment, 16S qPCR + linear-model strip ---------------------------------------------------
# same display as S3 (fold change vs 2A). 2S-2U (UV after extraction) were below Qubit range and never run by
# qPCR: shown as "not measured", no imputed value, excluded from qPCR models. Dashed line = extraction-blank
# background (highest blank, as copies/g of an undiluted 0.3 g extract), not a formal LOD.

fig.s9 <- local({
  ymin.nm <- 0  # base of the axis: anchor for the fold-change text and the "not measured" marks
  s2 <- get.samp(phy2) %>%
    mutate(lbl=as.character(lbl)) %>%
    left_join(qpcr.tbl %>% select(sample,copies.per.g,log10.fc,measured),by="sample") %>%
    mutate(fc.lbl=case_when(lbl=="2A" ~ "",
                            measured ~ sprintf("%+.1f",log10.fc) %>% str_replace("^[+-]0[.]0$","0.0") %>% str_replace("-","\u2212"),
                            TRUE ~ "not measured"))
  w2 <- qpcr.wells %>%
    filter(experiment==2) %>%
    group_by(lbl) %>% arrange(well,.by_group=TRUE) %>%
    mutate(pos=factor(row_number())) %>% ungroup() %>%
    left_join(get.samp(phy2) %>% mutate(lbl=as.character(lbl)) %>% select(-experiment),by="lbl")
  g.qpcr <- ggplot(s2,aes(x=lbl,y=copies.per.g)) +
    geom_hline(yintercept=qpcr.blank.max/0.3,linetype="dashed",color="grey40") +
    # label for the dashed line, just outside the right edge of the last panel (clip off; room in plot.margin)
    geom_text(data=~filter(.x,lbl==max(lbl)),aes(x=Inf,y=qpcr.blank.max/0.3),label="highest\nblank",
              hjust=-0.12,lineheight=0.85,size=6.5/.pt,color="grey40") +
    geom_col(fill="steelblue",width=bar.width) +
    geom_point(data=w2,aes(y=copies.per.g.well,group=pos),position=position_dodge(width=0.5),
               shape=21,size=0.9,stroke=0.3,fill="white",color="grey15") +
    geom_point(data=~filter(.x,!measured),aes(y=ymin.nm),shape=4,size=1.5) +
    geom_text(data=~filter(.x,measured),aes(y=ymin.nm,label=fc.lbl),angle=90,hjust=-0.15,size=7/.pt,color="white") +
    # "not measured" starts above the blank line so the dashed line doesn't cross it
    geom_text(data=~filter(.x,!measured),aes(y=qpcr.blank.max/0.3,label=fc.lbl),angle=90,hjust=-0.15,size=7/.pt,color="grey15") +
    exp2.facet +
    # log scale with 0 at the base (as S3); epsilon 1e4 leaves room for the blank line.
    # explicit breaks: default breaks can mislabel a tick (e.g. 1e8 shown as 10^7)
    scale_y_continuous("Total bacterial load: 16S qPCR\n(copies per 2 µL extract per g)",trans=log_epsilon_trans(1e4),
                       breaks=c(0,10^(4:10)),labels=pretty_power10) +
    theme_bw(base_size=8) +
    # theme_bw() replaces theme.default: restore its borderless grey strips
    theme(strip.background=element_rect(fill="grey85",colour=NA)) +
    coord_cartesian(clip="off") +
    theme(!!!theme.settings,
          panel.spacing.x=exp2.panel.spacing.x,
          plot.margin=margin(5.5,30,5.5,5.5)) +
    ggplot2::labs(x="Sample")
  strip <- model.strip("exp2","16S qPCR, log10 copies/g",dig=2,plot.mm=100,base.size=8.5)
  g <- patchwork::wrap_plots(g.qpcr,strip$strip,ncol=1,heights=c(1,strip$ratio))
  width <- 180
  height <- 100*(1+strip$ratio)
  units <- "mm"
  environment()
})


# Fig S10: second experiment, ASV-level comparison with baseline, all samples -------------------------------

fig.s10 <- local({
  samples.all <- phy2 %>% get.samp() %>% pull(lbl)
  
  design <- "
    ABCDEF
    GHIJKL
    MNOPQR
    STU###
  "
  # overall label = plot title, not a blanked top facet layer (as in S4)
  g <- make.step2(samples.all,phy=phy2,dist=dist_2A,ymax=10) +  # ymax 10 as in Fig 6
    facet_manual_nested( . ~ treatment.lbl + time.lbl,
                  design=design,
                  labeller=label_parsed,
                  strip=strip_nested()) +
    ggtitle("Sample Treatment / Open Storage Time") +
    theme(plot.title=element_text(size=rel(0.8),hjust=0.5),plot.title.position="panel")
  width <- 25
  height <- 12
  units <- "in"
  environment()
})


# Fig S11: second experiment, ALDEx2 chart -----------------------------------------------------------------
# dominant untreated species (>= 1%) plus the strongest movers under autoclave or UV (DNA); cells = ALDEx2
# median log2 difference vs untreated; outlined = |effect| > 1

fig.s11 <- local({
  data.exp2 <- aldex$data.exp2
  trts <- names(trt.unicode)
  key.cols <- c("Phylum","Family","Genus","Species")
  tax2 <- get.tax(phy2 %>% collapse.level("Species")) %>% distinct(across(all_of(c(key.cols,"Order"))))
  ra2 <- phy2 %>% filter(treatment=="none") %>% collapse.level("Species") %>% get.otu.melt(filter.zero=FALSE) %>%
    group_by(across(all_of(key.cols))) %>% summarize(ra.none=100*mean(pctseqs),.groups="drop")
  # rows: dominant untreated members (>= 1%) plus the strongest movers under the destructive arms
  keep <- data.exp2 %>% filter(comparison %in% c("autoclave vs none","UV DNA vs none")) %>%
    group_by(across(all_of(key.cols))) %>% summarize(max.eff=max(abs(effect)),.groups="drop") %>%
    left_join(ra2,by=key.cols) %>% mutate(ra.none=coalesce(ra.none,0)) %>%
    filter(ra.none>=1 | max.eff>=2) %>%
    left_join(tax2,by=key.cols) %>%
    left_join(data.exp2 %>% distinct(across(all_of(key.cols)),label),by=key.cols) %>%
    mutate(group=pal.group(Phylum,Family,Order),row=str_glue("{label} ({ra.lab(ra.none)})"))
  # species absent from both arms of a comparison were not tested there: complete the grid as grey cells
  d2 <- keep %>% select(all_of(key.cols),row,group,ra.none) %>%
    crossing(comparison=paste(trts,"vs none")) %>%
    left_join(data.exp2 %>% select(all_of(key.cols),comparison,diff.btw,effect),by=c(key.cols,"comparison")) %>%
    mutate(trt=str_remove(comparison," vs none"),
           col=factor(trt.unicode[trt],levels=trt.unicode),
           panel=factor(if_else(trt %in% c("autoclave","autoclave+UV","UV DNA"),"Destructive","Mild"),
                        levels=c("Mild","Destructive")),
           value=diff.btw,mark=coalesce(abs(effect)>1,FALSE),
           row=fct_reorder(row,ra.none))
  n.tested2 <- data.exp2 %>% distinct(across(all_of(key.cols))) %>% nrow()
  cap2 <- str_glue("Not all taxa shown: {nrow(keep)} of {n.tested2} species tested, those at ≥ 1% in untreated samples ",
                   "or with |effect| ≥ 2 after autoclave or UV (DNA).\n",
                   "{sum(data.exp2$we.eBH < 0.05)} species reached BH-adjusted P < 0.05 (n = 3 per arm); outlined = |effect| > 1. ",
                   "Cells: ALDEx2 median log2 difference vs untreated; color capped at ±3;\n",
                   "grey = not detected in either arm. In parentheses: mean relative abundance in untreated samples.\n",
                   "All species: Supplementary Data 1.")
  height <- 0.16*n_distinct(d2$row)+1.5
  g <- tile.plot(d2,NULL,NULL,height)
  width <- 8.5
  units <- "in"
  environment()
})


# Fig S12: which ASVs make the Horn and Aitchison distances to baseline --------------------------------------
# Horn = sum_i (x_i - y_i)^2 / (sum x^2 + sum y^2) on proportions: additive per ASV. Aitchison: per-ASV mean over
# the 128 ALDEx2 MC instances of (clr_x - clr_y)^2 = share of the squared distance (same CLR/seed as Figs S2/S7).
# Shares summed by ASV abundance (mean of the sample and its baseline).

fig.s12 <- local({
  decompose <- function(phy,base.lbl,exp) {
    base <- get.samp(phy) %>% filter(lbl==base.lbl) %>% pull(sample)
    reads <- get.otu(phy,as.matrix=TRUE)
    set.seed(1)
    inst <- ALDEx2::aldex.clr(reads,conds=rep("all",ncol(reads)),mc.samples=128,denom="all",verbose=FALSE) %>%
      ALDEx2::getMonteCarloInstances()
    prop <- prop.table(reads,2)
    map(setdiff(colnames(prop),base),function(smp) {
      x <- prop[,smp]
      y <- prop[,base]
      tibble(exp=exp,sample=smp,otu=rownames(prop),mean.pct=(x+y)/2,
             horn=(x-y)^2/(sum(x^2)+sum(y^2)),ait.sq=rowMeans((inst[[smp]]-inst[[base]])^2))
    }) %>% list_rbind()
  }
  dec <- bind_rows(decompose(phy1,"1A","First experiment"),decompose(phy2,"2A","Second experiment"))
  bins <- c("<0.01%","0.01–0.1%","0.1–1%","1–10%","≥10%")
  dec <- dec %>% mutate(bin=cut(mean.pct,c(-Inf,1e-4,1e-3,1e-2,1e-1,Inf),labels=bins,right=FALSE))
  lbls <- bind_rows(get.samp(phy1),get.samp(phy2)) %>% select(sample,lbl)
  # check: the Horn decomposition sums to the distances plotted in Fig 1/4
  chk <- dec %>% group_by(sample) %>% summarize(horn=sum(horn)) %>%
    left_join(bind_rows(get.samp(phy1) %>% transmute(sample,fig.dist=dist_horn),
                        get.samp(phy2) %>% transmute(sample,fig.dist=dist_2A)),by="sample")
  shares <- dec %>%
    pivot_longer(c(horn,ait.sq),names_to="metric",values_to="contrib") %>%
    group_by(exp,sample,metric,bin) %>% summarize(contrib=sum(contrib),.groups="drop_last") %>%
    mutate(share=contrib/sum(contrib)) %>% ungroup() %>%
    left_join(lbls,by="sample") %>%
    mutate(metric=factor(recode(metric,horn="Horn",ait.sq="Aitchison"),c("Horn","Aitchison")))
  summ <- shares %>% group_by(exp,metric,sample) %>%
    summarize(below.0.1=sum(share[bin %in% bins[1:2]]),above.1=sum(share[bin %in% bins[4:5]]),.groups="drop") %>%
    group_by(exp,metric) %>% summarize(median.below.0.1=median(below.0.1),median.above.1=median(above.1),.groups="drop")
  bin.cols <- set_names(viridisLite::viridis(5,begin=0.15,end=0.85,direction=-1),bins)
  g <- ggplot(shares,aes(x=lbl,y=share,fill=bin)) +
    geom_col(width=0.85) +
    facet_grid(metric~exp,scales="free_x",space="free_x") +
    scale_y_continuous("Share of distance to baseline",labels=scales::label_percent(),expand=expansion(mult=c(0,0.02))) +
    scale_fill_manual("ASV relative abundance\n(mean of sample\nand baseline)",values=bin.cols) +
    xlab("Sample (distance to 1A / 2A)") +
    theme_bw(base_size=9) +
    # theme_bw() replaces theme.default: restore its borderless grey strips
    theme(strip.background=element_rect(fill="grey85",colour=NA)) +
    theme(!!!theme.settings,axis.text.x=element_text(size=7))
  cli::cli_inform("share fig: max |Horn decomposition − figure distance| = {signif(max(abs(chk$horn-chk$fig.dist)),2)}")
  width <- 11
  height <- 5
  units <- "in"
  environment()
})


# Table S1: per-sample QC -------------------------------------------------------------------------------------

tbl.s1 <- local({
  # PCR negative control in the exp-2 pool (exp 1 had none)
  neg.reads <- sum(sample_sums(phy.pcrneg.control))
  pre <- get.samp(phy.tyler,stats=TRUE) %>%
    mutate(asv.pre=colSums(otu_table(phy.tyler)>0)[sample]) %>%
    select(sample,input,nochim,reads.pre=nseqs,asv.pre)
  post <- get.samp(phy2,stats=TRUE) %>% transmute(sample,reads.post=nseqs,asv.post=Observed)
  s <- bind_rows(get.samp(phy1) %>% mutate(condition=str_glue("{temp}, {time}")),
                 get.samp(phy2) %>% mutate(condition=str_glue("{treatment}, {time}"))) %>%
    transmute(sample,lbl=as.character(lbl),experiment,
              # display labels as in the figures: unicode minus, degree sign, spaced "+"
              condition=as.character(condition) %>%
                str_replace("^-(\\d+)C","−\\1 °C") %>% str_replace("^(\\d+)C","\\1 °C") %>%
                str_replace_all("\\+"," + ") %>% str_replace("^none","untreated"))
  data <- s %>% left_join(pre,by="sample") %>% left_join(post,by="sample") %>%
    left_join(qpcr.tbl %>% select(sample,qubit,copies.per.g),by="sample") %>%
    mutate(
      # exp 1 had no decontam step (no negative control in its pool; high biomass)
      reads.final=if_else(experiment==1,reads.pre,reads.post),
      asv.final=if_else(experiment==1,asv.pre,asv.post),
      pct.removed=if_else(experiment==1,NA_real_,100*(reads.pre-reads.post)/reads.pre),
      # first experiment only: in the second, Qubit does not track bacterial template (autoclave), as in the figures
      flag.low.yield=experiment==1 & !is.na(qubit) & qubit<9,
      flag.not.quantified=is.na(qubit),
      flag.low.template=reads.final<neg.reads,
      flags=pmap_chr(list(flag.low.yield,flag.not.quantified,flag.low.template),function(a,b,c) {
        paste(c("low DNA yield","DNA below Qubit range","low template")[c(a,b,c)],collapse="; ")
      })) %>%
    arrange(experiment,lbl)
  gt <- data %>%
    transmute(group=exp.labels[paste0("exp",experiment)],Sample=lbl,Condition=condition,
              `Raw read pairs`=input,`After DADA2`=nochim,`Final reads`=reads.final,
              `% removed (decontam)`=pct.removed,
              # ASVs removed per sample
              `ASVs before filtering`=if_else(experiment==1,NA_integer_,as.integer(asv.pre)),`ASVs`=asv.final,
              `DNA (ng/µL)`=qubit,`16S copies/g`=copies.per.g,Flags=flags) %>%
    gt(groupname_col="group") %>%
    fmt_integer(c(`Raw read pairs`,`After DADA2`,`Final reads`,`ASVs before filtering`,ASVs)) %>%
    fmt_number(`% removed (decontam)`,decimals=2) %>%
    fmt_number(`DNA (ng/µL)`,n_sigfig=3) %>%
    fmt_scientific(`16S copies/g`,decimals=1) %>%
    sub_missing(missing_text="—") %>%
    gt.style()
  environment()
})


# Table S2: ASVs removed as contaminants with a decontam score ------------------------------------------------
# The other removals (ASVs in a single sample, score NA) are counted in the Methods; these were scored against
# PCRNeg4. Includes false removals of gut taxa reaching the negative by cross-talk.

tbl.s2 <- local({
  dc <- decontam::isNotContaminant(phy2.with.pcrneg,neg="is.neg.control",detailed=TRUE) %>%
    rownames_to_column("otu") %>% as_tibble()
  reads <- get.otu.melt(phy2.with.pcrneg,filter.zero=TRUE) %>%
    group_by(otu) %>%
    summarize(reads.neg=sum(numseqs[is.neg.control]),reads.samples=sum(numseqs[!is.neg.control]),
              n.samples=sum(!is.neg.control),.groups="drop")
  data <- dc %>% filter(!not.contaminant,!is.na(p)) %>%
    left_join(reads,by="otu") %>%
    left_join(get.tax(phy2.with.pcrneg) %>% select(otu,Phylum,Family,Species),by="otu") %>%
    mutate(ASV=str_remove(otu,";.*"),Phylum=recode(Phylum,Proteobacteria="Pseudomonadota")) %>%
    arrange(desc(reads.samples))
  gt <- data %>%
    transmute(ASV,Species,Family,Phylum,`Reads in PCR negative`=reads.neg,`Reads in samples`=reads.samples,
              `Samples (of 21)`=n.samples,`decontam score`=p) %>%
    gt() %>%
    fmt_integer(c(`Reads in PCR negative`,`Reads in samples`)) %>%
    fmt_number(`decontam score`,decimals=2) %>%
    tab_style(cell_text(style="italic"),cells_body(columns=Species)) %>%
    gt.style()
  cli::cli_inform("tbl.s2: {nrow(data)} scored removals; {sum(data$reads.samples)} sample reads")
  environment()
})


# Data S1: ALDEx2 results, every species tested, both experiments ---------------------------------------------
# (columns unused by an experiment are blank)

data.s1 <- local({
  data.exp1 <- aldex$data.exp1
  data.exp2 <- aldex$data.exp2
  data <- bind_rows(
    data.exp1 %>%
      transmute(experiment="First",comparison="GLM: temperature + storage time (24 stored aliquots)",
                species=label,phylum=Phylum,family=Family,mean.rel.abund.pct=mean.pct,
                R2.temperature=R2_temp,P.temperature=ep_temp,BH.temperature=eBH_temp,
                R2.time=R2_time,P.time=ep_time,BH.time=eBH_time,
                log2.shift.day3.vs.day0=shift.day3,log2.shift.day8.vs.day0=shift.day8,log2.shift.day11.vs.day0=shift.day11,
                `log2.shift.-20C.vs.-80C`=`shift.-20C`,`log2.shift.4C.vs.-80C`=shift.4C,
                `log2.shift.RT.vs.-80C`=`shift.room temp`),
    data.exp2 %>%
      transmute(experiment="Second",comparison=str_replace(comparison,"none","untreated"),
                species=label,phylum=Phylum,family=Family,n.untreated=n.ref,n.treated=n.alt,
                median.clr.untreated=rab.win.ref,median.clr.treated=rab.win.alt,
                log2.difference=diff.btw,effect,overlap,P.welch=we.ep,BH.welch=we.eBH,P.wilcoxon=wi.ep,BH.wilcoxon=wi.eBH))
  environment()
})


# text numbers: manuscript --------------------------------------------------------------------------------------
# Numbers reported only in the manuscript text (not carried by a figure or table). Each block: where the number
# appears and the sentence, then the calculation.

# Results (first experiment): "nearly all of the 28 species associated with storage duration had lower relative abundance at
# day 11" (+ Discussion: hits by family). Methods (statistics) + S11 legend:
# "only two species reached adjusted significance, both after autoclaving followed by UV-B irradiation".
# Needs data.s1.
ms.results.aldex <- local({
  d <- data.s1$data
  e1 <- d %>% filter(experiment == "First")
  exp1 <- e1 %>% summarize(species.tested = n(), bh.time = sum(BH.time < 0.05), bh.temp = sum(BH.temperature < 0.05),
                           bh.either = sum(BH.time < 0.05 | BH.temperature < 0.05),
                           time.lower.day11 = sum(BH.time < 0.05 & log2.shift.day11.vs.day0 < 0),
                           time.higher.day11 = sum(BH.time < 0.05 & log2.shift.day11.vs.day0 > 0))
  exp1.family <- e1 %>% group_by(family) %>%
    summarize(tested = n(), bh.time = sum(BH.time < 0.05), bh.temp = sum(BH.temperature < 0.05), .groups = "drop") %>%
    filter(bh.time > 0 | bh.temp > 0) %>% arrange(desc(bh.time), desc(bh.temp))
  e2 <- d %>% filter(experiment == "Second")
  exp2 <- e2 %>% group_by(comparison) %>%
    summarize(species.tested = n(), bh.welch.05 = sum(BH.welch < 0.05), bh.wilcoxon.05 = sum(BH.wilcoxon < 0.05),
              min.bh.welch = min(BH.welch), .groups = "drop")
  exp2.hits <- e2 %>% filter(BH.welch < 0.05) %>% select(comparison, species, phylum, log2.difference, effect, BH.welch, BH.wilcoxon)
  environment()
})
# ms.results.aldex$exp1; ms.results.aldex$exp1.family; ms.results.aldex$exp2; ms.results.aldex$exp2.hits

# Results (second experiment): "... in autoclaved samples it showed that the dominant gut species fell by
# at least 1.5 log10 in absolute terms, while the Pseudomonadota ... amounted to at most ~1% of the untreated
# sample's bacterial 16S load."
# Absolute amount of a taxon = relative abundance x 16S load (copies per 2 µL extract per g; constant factor cancels).
ms.results.absolute <- local({
  risers <- c("Achromobacter denitrificans", "Pseudomonas fluorescens", "Pseudomonas protegens", "Ewingella americana")
  m <- get.otu.melt(phy2) %>%
    group_by(sample, lbl, Phylum, Species) %>%
    summarize(pctseqs = sum(pctseqs), .groups = "drop") %>%
    left_join(qpcr.tbl %>% select(sample, copies.per.g), by = "sample")
  load.2A <- m %>% filter(lbl == "2A") %>% pull(copies.per.g) %>% unique()
  # dominant gut species of the untreated sample = top 10 species in 2A
  top.2A <- m %>% filter(lbl == "2A") %>% slice_max(pctseqs, n = 10) %>% select(Species, base = pctseqs)
  samp <- get.samp(phy2) %>% transmute(sample, lbl = as.character(lbl), treatment = as.character(treatment), time = as.character(time))
  # extraction-blank line as drawn in S9 (max blank copies/well over a 0.3 g sample), in sample units
  blank.line <- qpcr.blank.max / 0.3
  per.sample <- m %>%
    group_by(sample, lbl) %>%
    summarize(copies.per.g = first(copies.per.g),
              riser.pct = 100 * sum(pctseqs[Species %in% risers]),
              pseudo.pct = 100 * sum(pctseqs[Phylum == "Pseudomonadota"]),
              pseudo.top = paste(head(Species[Phylum == "Pseudomonadota"][order(-pctseqs[Phylum == "Pseudomonadota"])], 3), collapse = "; "),
              .groups = "drop") %>%
    mutate(load.log10fc = log10(copies.per.g / load.2A),
           # absolute amount as % of untreated 2A's total 16S load
           riser.pct.of.2A = riser.pct * copies.per.g / load.2A,
           pseudo.pct.of.2A = pseudo.pct * copies.per.g / load.2A,
           riser.x.blank = riser.pct / 100 * copies.per.g / blank.line) %>%
    left_join(samp, by = c("sample", "lbl"))
  gut <- m %>% inner_join(top.2A, by = "Species") %>%
    mutate(abs.log10fc = log10(pmax(pctseqs, 1e-6) * copies.per.g / (base * load.2A))) %>%
    group_by(lbl) %>%
    summarize(gut.median.abs.log10fc = median(abs.log10fc), gut.n.absent = sum(pctseqs == 0), .groups = "drop")
  riser.2A <- per.sample %>% filter(lbl == "2A") %>% pull(riser.pct.of.2A)
  tbl <- per.sample %>% left_join(gut, by = "lbl") %>%
    mutate(riser.abs.fold = riser.pct.of.2A / riser.2A)
  autoclave <- tbl %>% filter(lbl == "2A" | str_detect(treatment, "autoclave")) %>% arrange(lbl)
  # ranges over the 6 autoclave-arm samples
  ac <- autoclave %>% filter(lbl != "2A")
  summary <- tibble(
    top10.pct.of.2A = 100 * sum(top.2A$base),
    load.log10fc = str_glue("{round(min(ac$load.log10fc), 2)} to {round(max(ac$load.log10fc), 2)}"),
    gut.log10fc.excl.2O = str_glue("{round(min(ac$gut.median.abs.log10fc[ac$lbl != '2O']), 2)} to {round(max(ac$gut.median.abs.log10fc[ac$lbl != '2O']), 2)}"),
    gut.log10fc.2O = round(ac$gut.median.abs.log10fc[ac$lbl == "2O"], 2),
    riser.fold = str_glue("{signif(min(ac$riser.abs.fold), 2)} to {signif(max(ac$riser.abs.fold), 2)}"),
    riser.pct.of.2A = str_glue("{signif(min(ac$riser.pct.of.2A), 2)} to {signif(max(ac$riser.pct.of.2A), 2)}"),
    pseudo.pct.of.2A = str_glue("{signif(min(ac$pseudo.pct.of.2A), 2)} to {signif(max(ac$pseudo.pct.of.2A), 2)}"),
    riser.x.blank = str_glue("{signif(min(ac$riser.x.blank), 2)} to {signif(max(ac$riser.x.blank), 2)}"))
  # resident gut Pseudomonadota in untreated/mild arms, as % of 2A load (contrast for the risers)
  mild <- tbl %>% filter(!str_detect(treatment, "autoclave"), lbl != "2A") %>%
    select(lbl, treatment, pseudo.pct, pseudo.pct.of.2A, pseudo.top) %>% arrange(lbl)
  # "did not change the conclusions for storage or mild treatments": load and dominant-species change per arm
  by.treatment <- tbl %>% filter(!is.na(copies.per.g)) %>% group_by(treatment) %>%
    summarize(n = n(), n.qpcr = sum(!is.na(copies.per.g)),
              load.median = median(load.log10fc, na.rm = TRUE), load.min = min(load.log10fc, na.rm = TRUE),
              gut.median = median(gut.median.abs.log10fc, na.rm = TRUE), .groups = "drop")
  # first experiment: load change vs Day 0 by day (low-yield day-11 extractions flagged in Table S1)
  exp1 <- qpcr.tbl %>% filter(as.character(experiment) == "1", measured) %>%
    left_join(get.samp(phy1) %>% transmute(sample, time = as.character(time)), by = "sample")
  exp1.load <- exp1 %>% group_by(time) %>%
    summarize(n = n(), fc.min = min(log10.fc), fc.median = median(log10.fc), fc.max = max(log10.fc), .groups = "drop")
  # load tracks extraction yield: extracts were diluted to a fixed concentration, so per-well copies vary little and
  # copies/g follows the Qubit yield (low-yield extracts ran undiluted)
  exp1.yield <- tibble(n = nrow(exp1),
                       well.log10.range = str_glue("{round(min(log10(exp1$qty.mean)), 2)} to {round(max(log10(exp1$qty.mean)), 2)}"),
                       load.log10.range = str_glue("{round(min(log10(exp1$copies.per.g)), 2)} to {round(max(log10(exp1$copies.per.g)), 2)}"),
                       cor.load.qubit = cor(log10(exp1$copies.per.g), log10(exp1$qubit)))
  environment()
})
# ms.results.absolute$autoclave %>%
#   select(lbl, treatment, time, load.log10fc, riser.pct, riser.pct.of.2A, riser.abs.fold, riser.x.blank,
#          pseudo.pct.of.2A, gut.median.abs.log10fc) %>%
#   mutate(across(where(is.double), ~signif(.x, 3)))
# ms.results.absolute$summary; ms.results.absolute$mild; ms.results.absolute$by.treatment; ms.results.absolute$exp1.load; ms.results.absolute$exp1.yield

# Methods (Sequencing): "These were a PCR-negative control, an extraction blank, and a mock community of DNA (ZymoBIOMICS
# Microbial Community DNA Standard, D6305). The mock yielded all eight bacterial members ... at 0.5-1.9 times their expected
# 16S rRNA gene proportions, with < 0.2% of reads from other taxa. ... against this negative control (10,471 reads). ...
# (21 ASVs; Supplementary Table S2) and ... all 9,282 single-sample ASVs. ... which cost the samples without autoclave or DNA UV
# treatment 0.4-2.6% of reads." (untreated alone = 0.4-1.0%)
# Also: Pseudomonadota share before filtering in the low-template samples; the extraction blank's top ASVs in the samples
# and the PCR negative; PERMANOVA without filtering (Results, second experiment: R² with and without filtering).
ms.methods.controls <- local({
  is.pseudo <- function(p) { p %in% c("Proteobacteria", "Pseudomonadota") }
  asv.id <- function(otu) { str_remove(otu, ";.*") }
  # controls: pool2 (second experiment) only; the first experiment's pool had none. The build drops EB4/Zymo4.
  full <- list(phy.dada2 = read_rds("data/phy.controls.rds"))  # second-pool controls from the full DADA2 run
  ctl.names <- str_subset(sample_names(full$phy.dada2), "^(EB4|Zymo4|PCRNeg4)")
  ctl.melt <- get.otu.melt(prune_samples(ctl.names, full$phy.dada2), filter.zero = TRUE) %>%
    mutate(control = str_remove(sample, "\\.\\..*"), asv = asv.id(otu))
  controls <- ctl.melt %>% group_by(control) %>% summarize(reads = sum(numseqs), asvs = n(), .groups = "drop")
  # mock: ZymoBIOMICS D6305, expected 16S proportions of the 8 bacteria (manufacturer, 16S only); yeasts not 16S targets
  mock.expected <- tribble(~member, ~genus, ~expected.pct,
    "Bacillus subtilis", "Bacillus", 17.4, "Limosilactobacillus fermentum", "Limosilactobacillus|Lactobacillus", 18.4,
    "Salmonella enterica", "Salmonella", 10.4, "Escherichia coli", "Escherichia", 10.1,
    "Staphylococcus aureus", "Staphylococcus", 15.5, "Listeria monocytogenes", "Listeria", 14.1,
    "Enterococcus faecalis", "Enterococcus", 9.9, "Pseudomonas aeruginosa", "Pseudomonas", 4.2)
  zymo <- ctl.melt %>% filter(control == "Zymo4")
  mock <- mock.expected %>%
    mutate(observed.pct = map_dbl(genus, ~100 * sum(zymo$numseqs[str_detect(coalesce(zymo$Genus, ""), str_glue("^({.x})$"))]) / sum(zymo$numseqs)),
           ratio = observed.pct / expected.pct)
  mock.other.pct <- 100 - sum(mock$observed.pct)
  # extraction blank: top ASVs, and the same ASVs across the second-experiment samples before filtering
  eb <- ctl.melt %>% filter(control == "EB4") %>% mutate(pct = 100 * numseqs / sum(numseqs)) %>%
    arrange(desc(numseqs)) %>% select(asv, Genus, Species, reads = numseqs, pct)
  top.eb <- eb$asv[1]
  pre <- get.otu.melt(phy2.contam, filter.zero = FALSE) %>% mutate(asv = asv.id(otu)) %>%
    group_by(sample) %>% mutate(pct = 100 * numseqs / sum(numseqs)) %>% ungroup()
  top.eb.in.samples <- pre %>% filter(asv == top.eb) %>% select(lbl, treatment, time, reads = numseqs, pct) %>% arrange(lbl)
  top.eb.in.pcrneg <- ctl.melt %>% filter(control == "PCRNeg4", asv == top.eb) %>% pull(numseqs) %>% sum()
  # decontam: ASVs removed, single-sample (score NA) vs scored
  dc <- decontam::isNotContaminant(phy2.with.pcrneg, neg = "is.neg.control", detailed = TRUE) %>%
    rownames_to_column("otu") %>% as_tibble()
  removal <- dc %>% filter(!not.contaminant) %>% count(scored = !is.na(p))
  scored.otus <- dc %>% filter(!not.contaminant, !is.na(p)) %>% pull(otu)
  # per sample: reads removed (all removals, and the 21 scored ones), Pseudomonadota share before and after
  share <- function(m) {
    m %>% group_by(sample) %>%
      summarize(reads = sum(numseqs), asvs = sum(numseqs > 0),
                pseudo.pct = 100 * sum(numseqs[is.pseudo(Phylum)]) / sum(numseqs), .groups = "drop")
  }
  per.sample <- share(pre) %>% rename_with(~str_c(.x, ".pre"), -sample) %>%
    left_join(share(get.otu.melt(phy2, filter.zero = FALSE)) %>% rename_with(~str_c(.x, ".post"), -sample), by = "sample") %>%
    left_join(pre %>% group_by(sample) %>% summarize(scored.reads = sum(numseqs[otu %in% scored.otus]), .groups = "drop"), by = "sample") %>%
    left_join(get.samp(phy2.contam) %>% select(sample, lbl, treatment, time), by = "sample") %>%
    mutate(pct.removed = 100 * (1 - reads.post / reads.pre), pct.removed.scored = 100 * scored.reads / reads.pre) %>%
    arrange(lbl) %>% select(lbl, treatment, time, everything(), -sample)
  untreated.scored <- per.sample %>% filter(treatment == "none") %>% pull(pct.removed.scored) %>% range()
  # Methods "0.4-2.6%" = all removals in the samples without autoclave or DNA UV (2A-2L)
  mild.removed <- per.sample %>% filter(!str_detect(treatment, "autoclave|UV DNA")) %>% pull(pct.removed) %>% range()
  # largest change in Pseudomonadota share (percentage points) from filtering, apart from 2U (98% of reads removed)
  pseudo.shift <- per.sample %>% filter(lbl != "2U") %>% mutate(shift = pseudo.pct.post - pseudo.pct.pre) %>%
    slice_max(abs(shift), n = 1) %>% select(lbl, pseudo.pct.pre, pseudo.pct.post, shift)
  # PERMANOVA without filtering (same model as stats); with-filter values from stats
  set.seed(1)
  d2c <- list(Horn = calc.distance(phy2.contam, "horn"), Aitchison = calc.distance(phy2.contam, ~aldex.aitchison(.x)))
  s2c <- get.samp(phy2.contam, stats = TRUE)
  perm.off <- imap(d2c, ~adonis.table(.x, s2c, stats$f2, by = "margin") %>% mutate(metric = .y)) %>% list_rbind()
  perm.on <- imap(stats$d2, ~adonis.table(.x, stats$s2, stats$f2, by = "margin") %>% mutate(metric = .y)) %>% list_rbind()
  decontam.off <- bind_rows(perm.on %>% mutate(filter = "on"), perm.off %>% mutate(filter = "off")) %>%
    filter(!term %in% c("Residual", "Total")) %>% select(metric, term, filter, R2, P) %>%
    pivot_wider(names_from = filter, values_from = c(R2, P))
  environment()
})
# ms.methods.controls$controls; ms.methods.controls$mock; ms.methods.controls$mock.other.pct; head(ms.methods.controls$eb); ms.methods.controls$top.eb.in.samples; ms.methods.controls$top.eb.in.pcrneg
# ms.methods.controls$removal; ms.methods.controls$per.sample; ms.methods.controls$untreated.scored; ms.methods.controls$mild.removed; ms.methods.controls$pseudo.shift; ms.methods.controls$decontam.off

# Methods (qPCR): "Because the elution volume cancels when copies are expressed per ng of template DNA, we checked the
# main qPCR findings on that scale as well." (autoclaved load fell in every
# sample, gut species > 10-fold; low-yield day-11 drop = DNA recovery)
# copies per ng = mean copies per well / (2 uL x template concentration), template = Qubit / dilution factor.
# The elution volume varied and was not recorded; it cancels here because both numbers come from the same extract.
ms.methods.per.ng <- local({
  s <- bind_rows(get.samp(phy1) %>% transmute(sample,time=as.character(time),grp=as.character(temp)),
                 get.samp(phy2) %>% transmute(sample,time=as.character(time),grp=as.character(treatment)))
  d <- qpcr.tbl %>% filter(measured) %>%
    left_join(s,by="sample") %>%
    mutate(experiment=as.character(experiment),
           copies.per.ng=qty.mean/(2*qubit/dilution)) %>%
    group_by(experiment) %>%
    mutate(lfc.g=log10.fc,
           lfc.ng=log10(copies.per.ng/exp(mean(log(copies.per.ng[lbl %in% c("1A","1B","2A")])))),
           lfc.qubit=log10(qubit/exp(mean(log(qubit[lbl %in% c("1A","1B","2A")]))))) %>%
    ungroup() %>%
    mutate(set=case_when(experiment=="1" & qubit<9 ~ "exp1 low-yield day 11",
                         experiment=="1" ~ str_glue("exp1 {time}"),
                         TRUE ~ str_glue("exp2 {grp}")))
  by.set <- d %>% group_by(set) %>%
    summarize(n=n(),g.min=min(lfc.g),g.max=max(lfc.g),ng.min=min(lfc.ng),ng.max=max(lfc.ng),
              qubit.min=min(lfc.qubit),qubit.max=max(lfc.qubit),.groups="drop")
  autoclave <- d %>% filter(experiment=="2",str_detect(grp,"autoclave")) %>%
    select(lbl,grp,time,qubit,dilution,copies.per.ng,lfc.g,lfc.ng,lfc.qubit) %>% arrange(lbl)
  environment()
})
# ms.methods.per.ng$by.set; ms.methods.per.ng$autoclave

# Methods (Sequencing): "Repeating the filtering with the extraction blank added as a second negative control changed the call
# for four ASVs, none of them Pseudomonadota, and changed no sample's Pseudomonadota share by more than 1 percentage point." The build scores against PCRNeg4 only (phy2.with.pcrneg);
# here EB4 (dropped by the build) is added as a second negative, same isNotContaminant() call (threshold 0.5).
ms.methods.decontam.blank <- local({
  full <- list(phy.dada2 = read_rds("data/phy.controls.rds"))  # second-pool controls from the full DADA2 run
  eb <- prune_samples(str_subset(sample_names(full$phy.dada2), "^EB4"), full$phy.dada2) %>% get.otu(as.matrix = TRUE)
  m <- get.otu(phy2.with.pcrneg, as.matrix = TRUE) %>% t()
  eb.row <- matrix(0, nrow = 1, ncol = ncol(m), dimnames = list("EB4", colnames(m)))
  shared <- intersect(colnames(m), rownames(eb))
  eb.row[1, shared] <- eb[shared, 1]
  is.pcrneg <- rownames(m) == "PCRNeg4"
  call.pcr <- isNotContaminant(m, neg = is.pcrneg, detailed = TRUE)
  call.both <- isNotContaminant(rbind(m, eb.row), neg = c(is.pcrneg, TRUE), detailed = TRUE)
  samp <- m[!is.pcrneg, , drop = FALSE]
  calls <- get.tax(phy2.with.pcrneg) %>% select(otu, Phylum, Genus, Species) %>%
    mutate(kept.pcr = call.pcr$not.contaminant, p.pcr = call.pcr$p, kept.both = call.both$not.contaminant, p.both = call.both$p,
           eb.reads = eb.row[1, otu], sample.reads = colSums(samp)[otu], samples.present = colSums(samp > 0)[otu])
  changed <- calls %>% filter(kept.pcr != kept.both)
  eb.top <- calls %>% filter(eb.reads > 0) %>% arrange(desc(eb.reads)) %>% head(5)
  eb.unshared <- sum(eb[, 1] > 0) - sum(eb.row > 0)
  is.pseudo <- calls$Phylum %in% c("Proteobacteria", "Pseudomonadota")
  pseudo.pct <- function(keep) { 100 * rowSums(samp[, keep & is.pseudo, drop = FALSE]) / rowSums(samp[, keep, drop = FALSE]) }
  per.sample <- get.samp(phy2.with.pcrneg) %>% filter(sample != "PCRNeg4") %>% select(sample, lbl, treatment, time) %>%
    mutate(pseudo.pct.pcr = pseudo.pct(calls$kept.pcr)[sample], pseudo.pct.both = pseudo.pct(calls$kept.both)[sample],
           shift = pseudo.pct.both - pseudo.pct.pcr) %>% arrange(lbl)
  environment()
})
# ms.methods.decontam.blank$changed; ms.methods.decontam.blank$eb.top; ms.methods.decontam.blank$per.sample

# Methods (qPCR): "Samples were run on two plates (standard-curve R² 0.88 and 0.93)." and "Extraction blanks (mean Ct 27.3–29.7)
# were run alongside the samples". R² = one value per plate from the lab's run sheet (data/qpcr_plate_r2.csv); blank Ct = mean of each
# blank's triplicate wells (data/qpcr_wells.csv, built by data-raw/make_qpcr.R), range over the four blanks.
ms.methods.qpcr.qc <- local({
  r2 <- read_csv("data/qpcr_plate_r2.csv", show_col_types = FALSE)
  wells <- read_csv("data/qpcr_wells.csv", show_col_types = FALSE)
  blanks <- wells %>% filter(str_detect(lab.id, "^EB")) %>% mutate(ct = as.numeric(ct)) %>%
    group_by(lab.id, plate) %>% summarize(n.wells = n(), mean.ct = mean(ct), min.ct = min(ct), max.ct = max(ct), .groups = "drop")
  summary <- tibble(r2.plates = paste(round(r2$r2, 3), collapse = " / "),
                    blank.mean.ct.range = paste(round(range(blanks$mean.ct), 1), collapse = "–"),
                    blank.well.ct.range = paste(round(range(blanks$min.ct, blanks$max.ct), 1), collapse = "–"))
  environment()
})
# ms.methods.qpcr.qc$r2; ms.methods.qpcr.qc$blanks; ms.methods.qpcr.qc$summary


# save figures, tables and data to plots/ -----------------------------------------------------------------------

if (FALSE) {
  dir.create("plots",showWarnings=FALSE)
  # main figures: PDF + EPS
  figs.main <- list("fig 1 - exp1 taxdist"=fig.1,
                    "fig 2 - exp1 pcoa horn"=fig.2,
                    "fig 3 - exp1 step selected"=fig.3,
                    "fig 4 - exp2 taxdist"=fig.4,
                    "fig 5 - exp2 pcoa horn"=fig.5,
                    "fig 6 - exp2 step selected"=fig.6)
  iwalk(figs.main,function(f,name) {
    ggsave(str_glue("plots/{name}.pdf"),f$g,width=f$width,height=f$height,units=f$units,device=cairo_pdf)
    ggsave(str_glue("plots/{name}.eps"),f$g,width=f$width,height=f$height,units=f$units,device=cairo_ps)
  })
  # supplementary figures: PDF (assembled by Supp Figures.qmd)
  figs.supp <- list("fig S1 - exp1 invsimpson"=fig.s1,
                    "fig S2 - exp1 pcoa aitchison"=fig.s2,
                    "fig S3 - exp1 qPCR"=fig.s3,
                    "fig S4 - exp1 step all"=fig.s4,
                    "fig S5 - exp1 aldex2"=fig.s5,
                    "fig S6 - exp1 e3 per-asv"=fig.s6,
                    "fig S7 - exp2 pcoa aitchison"=fig.s7,
                    "fig S8 - exp2 invsimpson"=fig.s8,
                    "fig S9 - exp2 qpcr"=fig.s9,
                    "fig S10 - exp2 step all"=fig.s10,
                    "fig S11 - exp2 aldex2"=fig.s11,
                    "fig S12 - horn vs aitchison share"=fig.s12)
  iwalk(figs.supp,function(f,name) {
    ggsave(str_glue("plots/{name}.pdf"),f$g,width=f$width,height=f$height,units=f$units,device=cairo_pdf)
  })
  # typeset supplementary tables (gt objects for Supp Figures.qmd) and the supplementary data file
  write_rds(tbl.s1$gt,file="plots/tbl S1 - qc.rds")
  write_rds(tbl.s2$gt,file="plots/tbl S2 - contaminant asvs.rds")
  write_csv(data.s1$data,"plots/data S1 - aldex2 all species.csv",na="")
}
