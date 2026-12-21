#!/usr/bin/env Rscript
# Render depth profiles at both ranks and the rarefaction curves at native dimensions.
suppressPackageStartupMessages({library(tidyverse);library(vegan);library(patchwork);library(grid)})
project_root <- normalizePath(".")
HERE <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
stopifnot(capabilities("cairo"))
pdf(NULL)
if (!exists("theme_pub")) {
  theme_pub <- function(base_size = 8, base_family = "Helvetica") {
    theme_classic(base_size = base_size, base_family = base_family) +
      theme(
        axis.line = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.key = element_blank()
      )
  }
}

save_grob <- function(g, name, w, h, panel_box=NULL) {
  cairo_pdf(file.path(HERE,name),width=w/72,height=h/72,family='Helvetica',bg='transparent')
  grid.newpage()
  if(!is.null(panel_box)) {
    j<-match('panel',g$layout$name);stopifnot(!is.na(j));cell<-g$layout[j,]
    g$widths[cell$l]<-unit(panel_box[3]-panel_box[1],'bigpts')
    g$heights[cell$t]<-unit(panel_box[4]-panel_box[2],'bigpts')
    left<-convertWidth(sum(g$widths[seq_len(cell$l-1)]),'bigpts',valueOnly=TRUE)
    top<-convertHeight(sum(g$heights[seq_len(cell$t-1)]),'bigpts',valueOnly=TRUE)
    ww<-convertWidth(sum(g$widths),'bigpts',valueOnly=TRUE)
    hh<-convertHeight(sum(g$heights),'bigpts',valueOnly=TRUE)
    pushViewport(viewport(x=unit(panel_box[1]-left,'bigpts'),y=unit(h-panel_box[2]+top,'bigpts'),
                          width=unit(ww,'bigpts'),height=unit(hh,'bigpts'),just=c('left','top')))
  }
  grid.draw(g);grid.force()
  dev.off()
}
shift_text <- function(g,dx=0,dy=0) {
  if(inherits(g,'text')) {g$x<-g$x+unit(dx,'bigpts');g$y<-g$y-unit(dy,'bigpts')}
  if(!is.null(g$grobs))g$grobs<-lapply(g$grobs,shift_text,dx=dx,dy=dy)
  if(!is.null(g$children))for(i in seq_along(g$children))g$children[[i]]<-shift_text(g$children[[i]],dx,dy)
  g
}
move <- function(g,name,dx=0,dy=0) {
  i<-match(name,g$layout$name);stopifnot(!is.na(i))
  g$grobs[[i]]<-shift_text(g$grobs[[i]],dx,dy);g
}
save_fixed_composition <- function(g) {
  # Resolve the adopted native layout *before* changing any text grob. Otherwise
  # lazy grobWidth/grobHeight units can change the surrounding panel tracks.
  cairo_pdf(file.path(HERE,'S1_layout_probe.pdf'),width=522/72,height=522/72,family='Helvetica',bg='transparent')
  grid.newpage();grid.draw(g);grid.force()
  cells<-vector('list',nrow(g$layout))
  for(i in seq_len(nrow(g$layout))) {
    r<-g$layout[i,];n<-sprintf('%s.%d-%d-%d-%d',r$name,r$t,r$r,r$b,r$l)
    seekViewport(n)
    a<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE)
    b<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
    cells[[i]]<-list(name=r$name,bbox=c(a$x*72,522-b$y*72,b$x*72,522-a$y*72))
    upViewport(0)
  }
  dev.off()
  cairo_pdf(file.path(HERE,'native_S1.pdf'),width=522/72,height=522/72,family='Helvetica',bg='transparent')
  grid.newpage()
  for(i in order(g$layout$z)) {
    r<-cells[[i]];box<-r$bbox;piece<-g$grobs[[i]]
    if(inherits(piece,'zeroGrob')||box[3]-box[1]<1e-6||box[4]-box[2]<1e-6)next
    if(r$name=='xlab-t-1')piece<-shift_text(piece,dy=3)
    if(r$name=='xlab-t-3')piece<-shift_text(piece,dy=4)
    if(r$name=='tag-1')piece<-shift_text(piece,dy=13)
    if(r$name=='tag-3')piece<-shift_text(piece,dy=11)
    if(r$name %in% c('ylab-l-1','ylab-l-3'))piece<-shift_text(piece,dy=-10.5)
    pushViewport(viewport(x=unit(box[1],'bigpts'),y=unit(522-box[2],'bigpts'),
                          width=unit(box[3]-box[1],'bigpts'),height=unit(box[4]-box[2],'bigpts'),
                          just=c('left','top'),clip='off'))
    grid.draw(piece);popViewport()
  }
  dev.off()
}

# S1: the two depth axes share a physical offset.
raw_path <- file.path(project_root, "data", "arc_unrarefild", "ASV_Arc_200cm_delete_less200.txt")
retained_samples_path <- file.path(project_root, "data", "arc_60cm_202rare", "asv_202.txt")
tax_path <- file.path(project_root, "data", "file_A.txt")
env_path <- file.path(project_root, "data", "env_2024.csv")

missing_inputs <- c(raw_path, retained_samples_path, tax_path, env_path)[!file.exists(c(raw_path, retained_samples_path, tax_path, env_path))]
if (length(missing_inputs) > 0) {
  stop("Missing input file(s):\n", paste(missing_inputs, collapse = "\n"))
}

site_levels <- c("AZ", "SG", "LC", "NB")
site_display <- c(AZ = "AZ", SG = "SG", LC = "LC", NB = "NA")
dna_levels <- c("iDNA", "eDNA")
depth_levels_raw <- c("12_0_5", "11_5_10", "10_10_20", "09_20_40", "08_40_60")
depth_labels <- c(
  "12_0_5" = "0-5",
  "11_5_10" = "5-10",
  "10_10_20" = "10-20",
  "09_20_40" = "20-40",
  "08_40_60" = "40-60"
)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
other_label <- "Other / Unassigned"

display_site <- function(x) unname(site_display[as.character(x)])

clean_tax <- function(x) {
  x <- iconv(as.character(x), from = "", to = "UTF-8", sub = "")
  x <- str_replace(x, "^[a-z]__", "")
  x <- str_replace(x, "_(cl|or|fa|ge|sp)$", "")
  x <- str_replace_all(x, "_", " ")
  x[is.na(x) | x == "" | x == "NA"] <- "Unclassified"
  x
}

is_other_taxon <- function(x) {
  str_detect(str_to_lower(x), "^(unclassified|unassigned|other)$")
}

raw <- read.delim(raw_path, header = TRUE, row.names = 1, check.names = FALSE)
retained_samples <- colnames(read.delim(retained_samples_path, row.names = 1, check.names = FALSE))
tax_source <- read.delim(tax_path, header = TRUE, check.names = FALSE)
env <- read.csv(env_path, header = TRUE, check.names = FALSE) %>%
  filter(sample_id %in% retained_samples, depth < 60, site %in% site_levels, dna_type %in% dna_levels) %>%
  mutate(
    site = factor(site, levels = site_levels),
    site_label = factor(display_site(site), levels = site_display[site_levels]),
    dna_type = factor(dna_type, levels = dna_levels),
    depth_plot = factor(depths_cm_re, levels = rev(depth_levels_raw), labels = rev(depth_labels[depth_levels_raw]))
  )

tax <- tax_source %>%
  filter(asv_id %in% rownames(raw)) %>%
  select(asv_id, all_of(tax_cols))
counts <- raw

matched_samples <- retained_samples[retained_samples %in% env$sample_id & retained_samples %in% colnames(counts)]
if (length(matched_samples) != length(retained_samples)) {
  stop("Expected all 95 retained 0-60 cm samples in the unrarefied table and metadata.")
}
counts <- counts[, matched_samples, drop = FALSE]
counts <- counts[rowSums(counts, na.rm = TRUE) > 0, , drop = FALSE]
tax <- tax %>% filter(asv_id %in% rownames(counts))
env <- env %>% filter(sample_id %in% colnames(counts))

asv_long <- counts %>%
  as.data.frame() %>%
  rownames_to_column("asv_id") %>%
  pivot_longer(-asv_id, names_to = "sample_id", values_to = "reads") %>%
  left_join(tax, by = "asv_id") %>%
  left_join(env %>% select(sample_id, site, site_label, dna_type, depth_plot), by = "sample_id") %>%
  filter(!is.na(site)) %>%
  group_by(sample_id) %>%
  mutate(sample_rel = reads / sum(reads, na.rm = TRUE)) %>%
  ungroup()

make_rank_data <- function(rank, top_n = Inf) {
  base <- asv_long %>%
    mutate(taxon_raw = clean_tax(.data[[rank]]))

  totals <- base %>%
    group_by(taxon_raw) %>%
    summarise(total_abundance = sum(sample_rel, na.rm = TRUE), .groups = "drop") %>%
    mutate(is_other = is_other_taxon(taxon_raw)) %>%
    arrange(desc(total_abundance), taxon_raw)

  keep_taxa <- totals %>%
    filter(!is_other) %>%
    slice_head(n = top_n) %>%
    pull(taxon_raw)

  grouped <- base %>%
    mutate(taxon = if_else(taxon_raw %in% keep_taxa & !is_other_taxon(taxon_raw), taxon_raw, other_label))

  level_order <- grouped %>%
    group_by(taxon) %>%
    summarise(total_abundance = sum(sample_rel, na.rm = TRUE), .groups = "drop") %>%
    filter(taxon != other_label) %>%
    arrange(desc(total_abundance), taxon) %>%
    pull(taxon)
  level_order <- c(level_order, other_label)

  grouped %>%
    group_by(sample_id, site, site_label, dna_type, depth_plot, taxon) %>%
    summarise(prop = sum(sample_rel, na.rm = TRUE), .groups = "drop") %>%
    complete(
      nesting(sample_id, site, site_label, dna_type, depth_plot),
      taxon = level_order,
      fill = list(prop = 0)
    ) %>%
    group_by(site, site_label, dna_type, depth_plot, taxon) %>%
    summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      signed_prop = if_else(dna_type == "iDNA", -prop, prop),
      taxon = factor(taxon, levels = level_order)
    )
}

make_taxon_cols <- function(levels_in) {
  non_other <- setdiff(levels_in, other_label)
  palette <- c(
    "#B2182B", "#2166AC", "#1B9E77", "#E08214", "#7570B3", "#66A61E",
    "#C51B7D", "#8C510A", "#35978F", "#542788", "#D95F02", "#4D4D4D",
    "#A6761D", "#1F78B4", "#B2DF8A", "#FB9A99"
  )
  cols <- setNames(rep(palette, length.out = length(non_other)), non_other)
  c(cols, setNames("#BDBDBD", other_label))
}

taxon_italic_labels <- function(v) as.expression(lapply(as.character(v), function(x) {
  if (grepl("Other|unclassified|unassigned", x)) bquote(plain(.(x))) else bquote(italic(.(x)))
}))
make_rank_plot <- function(dat, rank_label) {
  fill_levels <- levels(dat$taxon)
  ggplot(dat, aes(x = signed_prop, y = depth_plot, fill = taxon)) +
    geom_segment(data = data.frame(gx = seq(-1, 1, by = 0.5)), aes(x = gx, xend = gx, y = 0.65, yend = 5.6),
                 inherit.aes = FALSE, colour = "grey87", linewidth = 0.20) +
    geom_segment(data = data.frame(gx = -1), aes(x = gx, xend = gx, y = 0.65, yend = 5.6),
                 inherit.aes = FALSE, colour = "black", linewidth = 0.45) +
    geom_col(width = 0.70, colour = "white", linewidth = 0.05, position = position_stack(reverse = TRUE)) +
    geom_vline(xintercept = 0, colour = "white", linewidth = 0.90) +
    geom_text(
      data = tibble(
        site_label = factor(rep(levels(dat$site_label), each = 2), levels = levels(dat$site_label)),
        x = rep(c(-0.50, 0.50), times = nlevels(dat$site_label)),
        y = factor("40-60", levels = levels(dat$depth_plot)),
        label = rep(c("iDNA", "eDNA"), times = nlevels(dat$site_label))
      ),
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE, size = 3.0, fontface = "bold", family = "Helvetica", colour = "grey18", vjust = 2.9
    ) +
    facet_wrap(~ site_label, nrow = 1) +
    scale_y_discrete(expand = expansion(add = c(1.35, 0.6))) +
    scale_fill_manual(values = make_taxon_cols(fill_levels), breaks = fill_levels, drop = FALSE,
                      labels = if (identical(rank_label, "Genus")) taxon_italic_labels(fill_levels) else waiver()) +
    scale_x_continuous(
      position = "top",
      breaks = seq(-1, 1, by = 0.5),
      labels = function(x) abs(x) * 100,
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(xlim = c(-1, 1), clip = "off") +
    labs(
      title = NULL,
      subtitle = NULL,
      x = "Relative abundance (%)",
      y = "Depth (cm)",
      fill = rank_label
    ) +
    theme_pub(base_size = 9.4, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", size = 11.0),
      plot.subtitle = element_text(size = 8.2, colour = "grey25", margin = margin(b = 2)),
      strip.placement = "outside",
      strip.text = element_text(face = "bold", size = 9.9, margin=margin(t=1,b=1)),
      strip.switch.pad.grid=unit(0,"pt"),
      axis.text.x = element_text(size = 8.2, angle = 45, hjust = 0.5, vjust = 0.5),
      axis.text.y = element_text(size = 8.8),
      axis.title = element_text(size = 9.8, face = "bold"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.line.y = element_blank(),
      panel.spacing = unit(1.2, "lines"),
      legend.position = "bottom",
      legend.title = element_text(size = 8.9, face = "bold"),
      legend.text = element_text(size = 8.0,margin=margin(l=3,r=3)),
      legend.box.spacing=unit(0,"pt"),
      legend.margin=margin(0,0,0,0),
      plot.margin=margin(5,10,2,5),
      legend.key.size = unit(0.40, "cm")
    ) +
    guides(fill = guide_legend(nrow = if (identical(rank_label, "Genus")) 4 else 2, byrow = TRUE))
}

phylum_data <- make_rank_data("Phylum", top_n = Inf)
genus_data <- make_rank_data("Genus", top_n = 12)

p_phylum <- make_rank_plot(phylum_data, "Phylum") +
  labs(tag = "A") +
  theme(
    plot.tag = element_text(face = "bold", size = 14, family = "Helvetica", colour = "black"),
    plot.tag.position = c(0, 1.02)
  )
p_genus <- make_rank_plot(genus_data, "Genus") +
  labs(tag = "B") +
  theme(
    plot.tag = element_text(face = "bold", size = 14, family = "Helvetica", colour = "black"),
    plot.tag.position = c(0, 1.02)
  )

si_taxonomy <- p_phylum / plot_spacer() / p_genus +
  plot_layout(heights = c(1, 0.065, 1.05)) +
  plot_annotation(
    theme = theme(
      plot.tag = element_text(
        face = "bold", size = 14, family = "Helvetica", colour = "black"
      ),
      plot.margin = margin(5, 5, 5, 5)
    )
  )

  pal<-RColorBrewer::brewer.pal(12,'Paired')[c(2,10,8,4,6,12,1,9,7,3,5,11)]
  for(rank in c('phylum','genus')) {
    dat<-get(paste0(rank,'_data'));lv<-levels(dat$taxon);taxa<-setdiff(lv,'Other / Unassigned')
    pp<-get(paste0('p_',rank))+labs(y='Soil depth (cm)')+
      scale_fill_manual(values=c(setNames(pal[seq_along(taxa)],taxa),'Other / Unassigned'='#C7C7C7'),breaks=lv,drop=FALSE,
                        labels=if(rank=='genus')taxon_italic_labels(lv)else waiver())
    assign(paste0('p_',rank),pp)
    write.csv(dat,file.path(HERE,paste0('S1_',rank,'_data.csv')),row.names=FALSE)
  }
  si_taxonomy[[1]]<-p_phylum;si_taxonomy[[3]]<-p_genus
  # Construct under the same Cairo font metrics as the adopted source. Building
  # this gtable on R's implicit base-PDF device changes lazy text measurements.
  cairo_pdf(file.path(HERE,'S1_metric_context.pdf'),width=522/72,height=522/72,family='Helvetica',bg='transparent')
  g<-patchworkGrob(si_taxonomy)
  dev.off()
  # The adopted artwork retains these small author-positioned offsets. These
  # changes are made to complete native grobs, before drawing and font subsetting.
  save_fixed_composition(g)

# S2A: draw all retained libraries using the fixed baseline annotation.
raw_path <- file.path(project_root, "data", "file_A.txt")
rare202_path <- file.path(project_root, "data", "arc_60cm_202rare", "asv_202.txt")
env_path <- file.path(project_root, "data", "env_2024.csv")

missing_inputs <- c(raw_path, rare202_path, env_path)[!file.exists(c(raw_path, rare202_path, env_path))]
if (length(missing_inputs) > 0) {
  stop("Missing input file(s):\n", paste(missing_inputs, collapse = "\n"))
}

site_levels <- c("AZ", "SG", "LC", "NB")
site_display <- c(AZ = "AZ", SG = "SG", LC = "LC", NB = "NA")
dna_levels <- c("iDNA", "eDNA")
metric_levels <- c("Shannon", "Observed_ASVs", "Evenness")
metric_labels <- c(
  Shannon = "Shannon diversity",
  Observed_ASVs = "Observed ASV richness",
  Evenness = "Pielou evenness"
)
site_cols <- c(AZ = "#F8766D", SG = "#7CAE00", LC = "#00BFC4", NB = "#C77CFF")
pool_cols <- c(iDNA = "#2474B5", eDNA = "#E88919")
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")

display_site <- function(x) unname(site_display[as.character(x)])

raw <- read.delim(raw_path, header = TRUE, row.names = 1, check.names = FALSE)
rare202 <- read.delim(rare202_path, header = TRUE, row.names = 1, check.names = FALSE)
env <- read.csv(env_path, header = TRUE, check.names = FALSE) %>%
  filter(depth < 60, site %in% site_levels, dna_type %in% dna_levels)

archaea_raw <- raw %>%
  filter(Kingdom == "Archaea")
raw_counts <- archaea_raw[, setdiff(colnames(archaea_raw), tax_cols), drop = FALSE]

matched_samples <- intersect(env$sample_id, colnames(raw_counts))
raw_counts <- raw_counts[, matched_samples, drop = FALSE]
raw_counts <- raw_counts[rowSums(raw_counts, na.rm = TRUE) > 0, , drop = FALSE]
raw_depth <- colSums(raw_counts, na.rm = TRUE)

rare202_samples <- intersect(colnames(rare202), colnames(raw_counts))
n_202 <- length(rare202_samples)

otu202 <- t(raw_counts[, rare202_samples, drop = FALSE])
meta202 <- tibble(sample_id = rownames(otu202)) %>%
  left_join(env, by = "sample_id") %>%
  mutate(
    site = factor(site, levels = site_levels),
    site_label = factor(display_site(site), levels = site_display[site_levels]),
    dna_type = factor(dna_type, levels = dna_levels)
  )

set.seed(42)
rarefaction_curve <- rarecurve(otu202, step = 10, sample = 202, tidy = TRUE) %>%
  rename(sample_id = Site, n_reads = Sample, n_asvs = Species) %>%
  left_join(meta202 %>% select(sample_id, site, site_label, dna_type), by = "sample_id")

p_rarefaction <- ggplot(
  rarefaction_curve %>% filter(n_reads <= 1500) %>%
    mutate(sample_id=factor(sample_id, levels=sort(unique(as.character(sample_id)),method="radix"))),
  aes(x = n_reads, y = n_asvs, group = sample_id, colour = site, linetype = dna_type)
) +
  geom_line(alpha = 0.60, linewidth = 0.42) +
  geom_vline(xintercept = 202, colour = "grey30", linetype = "dashed", linewidth = 0.55) +
  annotate(
    "text",
    x = 220,
    y = 125,
    label = "202 reads\nbaseline",
    hjust = 0,
    vjust = 1,
    size = 2.55,
    colour = "black",
    family = "Helvetica"
  ) +
  scale_colour_manual(values = site_cols, name = "Sites", labels = site_display[names(site_cols)], drop = FALSE) +
  scale_linetype_manual(values = c(iDNA = "solid", eDNA = "dashed"), name = "DNA pools", drop = FALSE) +
  scale_x_continuous(limits = c(0, 1500), labels = scales::comma, expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Sequencing depth (reads)",
    y = "Observed ASVs"
  ) +
  theme_pub(base_size = 9.8, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 11.2),
    plot.subtitle = element_text(size = 8.4, colour = "grey25", margin = margin(b = 3)),
    axis.text = element_text(size = 8.8),
    axis.title = element_text(size = 10.0, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 9.0, face = "bold"),
    legend.text = element_text(size = 8.3),
    plot.tag = element_text(face = "bold", size = 14, family = "Helvetica", colour = "black"),
    plot.tag.position = c(0, 1.02),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.5)
  )
p_rarefaction <- p_rarefaction + labs(tag = "A")
p_rarefaction <- p_rarefaction + theme(legend.position="none")
  p_rarefaction<-p_rarefaction+labs(y='Observed ASV richness')
  # The adopted A component has a 484.441 x 149.972 pt data rectangle.
  # Fixed physical component dimensions reproduce that geometry without scaling
  # its text or paths. The final compositor restores the original outer offset.
  g<-ggplotGrob(p_rarefaction)
  g<-move(g,'tag',dx=-0.789,dy=8.968)
  g<-move(g,'xlab-b',dx=-4,dy=-1.438)
  g<-move(g,'ylab-l',dx=-0.789,dy=-2)
  save_grob(g,'native_S2A.pdf',538,496,c(43.195,46.883667,527.636,196.855667))

stopifnot(n_202 == 95L)
dev.off()
