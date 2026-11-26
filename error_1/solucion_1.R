# Fui paso a paso y observe que en este caso si hay varios genes trazados a un punto de la via se separan
# por espacio no por "+" (ej hsa:5599 hsa:5601 hsa:5602) 
# Adicionalmente auqneu no es partre del error en si, hay algunos anotados como path:hsa04070 
# y nunca se maneja ello

library(punKEGGer)


kgml <- xml2::read_xml("https://rest.kegg.jp/get/hsa04910/kgml")

fetch_kegg_kgml("hsa04910")

g <- combine_kegg_network(kgml)
g


extract_kegg_nodes_x <- function (kgml) # Función modificada
{
  entries <- xml2::xml_find_all(kgml, "//entry")
  dplyr::select(
    dplyr::mutate(
      tidyr::unnest(
        dplyr::mutate(
          dplyr::mutate(
            tibble::tibble(
              id = xml2::xml_attr(entries, "id"),
              name = xml2::xml_attr(entries, "name"),
              type = xml2::xml_attr(entries, "type")
            ),
            meta_id = id
          ),
          kegg_ids = stringr::str_split(name, "\\+ | ") # Simlemente agregue un OR y espaci para que tome en cuenta casos como hsa:5599 hsa:5601 hsa:5602 
        ),
        kegg_ids
      ),
      kegg_ids = ifelse(grepl(pattern = "path:", x = kegg_ids), gsub("path:hsa", "hsa:", kegg_ids), kegg_ids), # Aqui elimino el path: de aquellos que lo tienen
      kegg_id = stringr::str_trim(kegg_ids),
      id = as.character(id),
    ),
    id,
    meta_id,
    type,
    kegg_id
  )
}

node_info <- extract_kegg_nodes_x(kgml)

kegg_dict <- 
  node_info |>
  dplyr::select(kegg_id)


meta_dict <- create_meta_dict(node_info, kegg_dict)

g_exp <- expand_metagraph(g, node_info, node_types = "gene")

g_annot <- annotate_kegg_graph(g_exp, meta_dict, identifiers = "kegg_id")

layout_tbl <- layout_kegg(kgml)
g_layout <- add_kegg_layout(g_annot, layout_tbl)
plot_kegg_graph(g_layout, id = "kegg_id")

