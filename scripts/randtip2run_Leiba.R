##
library(randtip)

# Species level-tree with randtip
# 23/3/26

load("randtip2run_Leiba.RData")
new.tree <- rand_tip(my.input, Tree_fixed, prune = TRUE, verbose = FALSE)
write.tree(new.tree, file="arbol.nwk")

##

for(i in 1:2){
  new.tree <- rand_tip(my.input, Tree_fixed, prune = TRUE, verbose = FALSE)
  save(new.tree, file=paste0("/Users/juliag.dealedo/ONE/Postdoc/Colaboraciones/Economic_botany_Leiba/Trees/Tree", i, ".RData"))
}
load("/Users/juliag.dealedo/ONE/Postdoc/Colaboraciones/Economic_botany_Leiba/Trees/Tree 1 .RData")


View(as.data.frame(new.tree$tip.label))
plot()