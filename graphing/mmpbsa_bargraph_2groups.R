# set working directory and confirm
setwd('path/to/data/')
getwd()

# import dependencies, install if needed
library(ggplot2)
library(tidyverse)

# import csv containing data, where column names are secondary structures, and the first column has all replicates of each enzyme
dfc <- read.csv('mmgpbsa_carniv.csv')

# set column names for both mm/gbsa and mm/pbsa since i calculated both, plus replicate indicating group, carnivorous or noncarnivorous_enzymeseed (grouping all carnivorous reps together)
# not needed if csv already has appropriate column names
colnames(dfc) <- c('replicate', 'mmgbsa', 'mmpbsa')

# use pivot_longer to reformat dataframe
# mutate here allows you to preserve the order of variables in the order given rather than R reordering alphabetically
# binding_energy indicates whether it's gbsa or pbsa
longc <- dfc |> pivot_longer(-replicate, names_to = 'binding_energy', values_to = 'affinity') |> separate(replicate, into = c('planttype', 'replicate'), sep = '_') |> mutate(binding_energy = factor(binding_energy, levels = unique(binding_energy)), planttype = factor(planttype, levels = unique(planttype)))

# use summarize to get mean and standard deviation
# i used mutate here to precalculate the upper and lower bounds but you can also do it in geom_errorbar
summc <- longc |> group_by(planttype, binding_energy) |> summarize(mean=mean(affinity), sd=sd(affinity), n=n(), .groups='drop') |> mutate(lower = mean-sd, upper = mean+sd)

# plot using ggplot, graphing the means +/- the standard deviations, color coding both by enzyme, grouping by either MM/GBSA or MM/PBSA
# individual data points AND error bars are both graphed which is the standard for showing reproducibility
ggplot(summc, aes(x = binding_energy, y = mean, fill = planttype)) + geom_col(position = position_dodge(width=0.9), color = 'black', linewidth = 0.5) + geom_errorbar(aes(ymin=lower, ymax=upper), position = position_dodge(width=0.9), width = 0.5) + geom_point(data = longc, aes(x = binding_energy, y = affinity), color = 'grey20', position = position_jitterdodge(jitter.width = 0.35, dodge.width = 0.9), size = 3, show.legend = FALSE) + scale_fill_manual(values = c(carniv='grey50', noncarniv='grey95')) + labs(x = 'Binding Affinity Method', y = 'Affinity (kcal mol-1)', fill = 'Plant Type') + theme_classic() + coord_cartesian(ylim = c(-100,0))
             
# export, keep the same hxw for all graphs for each figure, use cairo_ps to save with transparency
ggsave('mmgpbsa_carn_bar_v1.eps', height=10, width=10, dpi=300, device=cairo_ps)

# alternate, shorter code, making a different comparison and shorter width
dfc <- read.csv('mmgpbsa_vss2.csv')

longc <- dfc |> pivot_longer(-replicate, names_to = 'binding_energy', values_to = 'affinity') |> separate(replicate, into = c('type', 'replicate'), sep = '_') |> mutate(binding_energy = factor(binding_energy, levels = unique(binding_energy)), type = factor(type, levels = unique(type)))

summc <- longc |> group_by(type, binding_energy) |> summarize(mean=mean(affinity), sd=sd(affinity), n=n(), .groups='drop') |> mutate(lower = mean-sd, upper = mean+sd)

ggplot(summc, aes(x = binding_energy, y = mean, fill = type)) + geom_col(position = position_dodge(width=0.9), color = 'black', linewidth = 0.5) + geom_errorbar(aes(ymin=lower, ymax=upper), position = position_dodge(width=0.9), width = 0.5) + geom_point(data = longc, aes(x = binding_energy, y = affinity), color = 'grey20', position = position_jitterdodge(jitter.width = 0.35, dodge.width = 0.9), size = 3, show.legend = FALSE) + scale_fill_manual(values = c(dct='grey50', vss='grey95')) + labs(x = 'Binding Affinity Method', y = 'Affinity (kcal mol-1)', fill = 'Enzyme') + theme_classic() + coord_cartesian(ylim = c(-100,0))

ggsave('mmgpbsa_vss_v1.eps', height=10, width=9, dpi=300, device=cairo_ps)
