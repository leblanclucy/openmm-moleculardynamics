# set working directory
setwd('path/to/data/')
getwd()

# import dependencies
library(ggplot2)
library(tidyverse)
library(ggpmisc)
# patchwork is used to show multiple graphs at once, makes it much easier to export many at once
library(patchwork)

# import csv containing data, where the first column is x, and the second is y
dfreg <- read.csv('hbonds-vs-deltaH.csv')

# graph it using ggplot, adding a linear trend and confidence interval
# uses y ~ x as the regression method
# se=TRUE means show a 95% confidence interval around the regression line
# also set x/y limits and breaks
p1 <- ggplot(dfreg, aes(x=res1, y=mmgbsa)) + geom_smooth(method=lm, color='slateblue4', se=FALSE) + geom_point(size = 3) + theme_classic() + coord_cartesian(xlim = c(0,100), ylim = c(-90,-45)) + stat_poly_eq(method=lm, geom='text', use_label('eq', 'R2'), label.x=40, label.y=-45) + scale_x_continuous(breaks = scales::breaks_width(25)) + scale_y_continuous(breaks = scales::breaks_width(15))

p2 <- ggplot(dfreg, aes(x=res2, y=mmgbsa)) + geom_smooth(method=lm, color='slateblue4', se=FALSE) + geom_point(size = 3) + theme_classic() + coord_cartesian(xlim = c(0,100), ylim = c(-90,-45)) + stat_poly_eq(method=lm, geom='text', use_label('eq', 'R2'), label.x=40, label.y=-45) + scale_x_continuous(breaks = scales::breaks_width(25)) + scale_y_continuous(breaks = scales::breaks_width(15))

p3 <- ggplot(dfreg, aes(x=res3, y=mmgbsa)) + geom_smooth(method=lm, color='slateblue4', se=FALSE) + geom_point(size = 3) + theme_classic() + coord_cartesian(xlim = c(0,100), ylim = c(-90,-45)) + stat_poly_eq(method=lm, geom='text', use_label('eq', 'R2'), label.x=40, label.y=-45) + scale_x_continuous(breaks = scales::breaks_width(25)) + scale_y_continuous(breaks = scales::breaks_width(15))

p4 <- ggplot(dfreg, aes(x=res4, y=mmgbsa)) + geom_smooth(method=lm, color='slateblue4', se=FALSE) + geom_point(size = 3) + theme_classic() + coord_cartesian(xlim = c(0,100), ylim = c(-90,-45)) + stat_poly_eq(method=lm, geom='text', use_label('eq', 'R2'), label.x=40, label.y=-45) + scale_x_continuous(breaks = scales::breaks_width(25)) + scale_y_continuous(breaks = scales::breaks_width(15))

# graph all at once using patchwork in one horizontal row (so 4 columns)
p1 + p2 + p3 + p4 + plot_layout(ncol=4)

# export, making width >> height because there's 4 plots side by side and you want extra space for the y axis labels
ggsave('hbonds-vs-deltaH_v2.eps', height=4, width=18, dpi=300, device=cairo_ps)
