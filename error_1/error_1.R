library(punKEGGer)
library(dplyr)
library(tibble)
library(tidyr)


kgml <- xml2::read_xml("https://rest.kegg.jp/get/hsa04910/kgml")

fetch_kegg_kgml("hsa04910")

g <- combine_kegg_network(kgml)
g

node_info <- extract_kegg_nodes(kgml)

kegg_dict <- 
  node_info |>
  dplyr::select(kegg_id)


meta_dict <- create_meta_dict(node_info, kegg_dict)

g_exp <- expand_metagraph(g, node_info, node_types = "gene")

g_annot <- annotate_kegg_graph(g_exp, meta_dict, identifiers = "kegg_id")

layout_tbl <- layout_kegg(kgml)
g_layout <- add_kegg_layout(g_annot, layout_tbl)
plot_kegg_graph(g_layout, id = "kegg_id")

# Error in `ggraph::geom_edge_diagonal()`:
#   ! Problem while computing stat.
# ℹ Error occurred in the 1st layer.
# Caused by error in `if (any(from$circular)) ...`:
#   ! valor ausente donde TRUE/FALSE es necesario
# Run `rlang::last_trace()` to see where the error occurred.

#> Por lo que entiendo el error ocurre porque g layout contiene NAs
#> Estos NAs ocurren de que no son correctamente trazados a partir del diccionario

