# Me puse a revisar linea por linea del codigo y donde fallaba era en
# combine_kegg_network especificamente en la "subfuncion"
# parse_kegg_groups_x
# Ya que asume en group_entries <- xml2::xml_find_all(kgml, "//entry[@type='group']")
# Que el xml tiene un type = group lo cual en este caso no es cierto
# Debido a la ausenciad e "group", group_components falla

# Lo que modifique
parse_kegg_groups_x <- function(kgml) {
  group_entries <- xml2::xml_find_all(kgml, "//entry[@type='group']")
  group_components <- purrr::map_dfr(group_entries, function(entry) {
    group_id <- xml2::xml_attr(entry, "id")
    components <- xml2::xml_find_all(entry, ".//component")
    member_ids <- xml2::xml_attr(components, "id")
    tibble::tibble(member_id = member_ids, meta_id = group_id)
  })
  
  # Agregue esta condicional donde si no hay type = "group"
  # entonces group_components tiene 0 filas y se le asigna null al resultado que
  # saldria de esto
  if (nrow(group_components) == 0) {
    intra_group_edges <- NULL
  } else{ # En cambio si si tiene group entonces corre normal
    intra_group_edges <- dplyr::transmute(
      dplyr::filter(
        tidyr::unnest(
          dplyr::summarise(
            dplyr::group_by(group_components, meta_id),
            edges = list({
              ids <- member_id
              if (length(ids) > 1)
                combn(ids, 2, simplify = FALSE)
              else
                list()
            }),
            .groups = "drop"
          ),
          edges
        ),
        lengths(edges) == 2
      ),
      from = purrr::map_chr(edges, 1),
      to = purrr::map_chr(edges, 2),
      type = "group"
    )
    
  }
  
  return(list(mapping = group_components, edges = intra_group_edges))
  
}



combine_kegg_network_x <- function (kgml)
{
  edges_rel <- parse_kegg_relations_clean(kgml)
  group_parsed <- parse_kegg_groups_x(kgml)
  edges_grp <- group_parsed$edges
  mapping <- group_parsed$mapping
  edges <- dplyr::bind_rows(edges_rel, edges_grp)
  all_ids <- unique(c(edges$from, edges$to))
  node_tbl <- # El siguien te cambio esta en que mapping ahora deriva de un objeto con 0 filas
    ifelse(
      nrow(mapping) >= 1, # por lo tanto si tiene mas de una fila significa que el xml si tenia yun type = "group"
      # y corre normal
      dplyr::mutate(
        dplyr::left_join(tibble::tibble(id = all_ids), mapping, by = c(id = "member_id")),
        meta_id = dplyr::coalesce(meta_id, id)
      ), # si es falso (es decir sin filas y por lo tanto el xml no tenia type = "group" )
      dplyr::mutate(tibble::tibble(id = all_ids, meta_id = all_ids),
                    meta_id = dplyr::coalesce(meta_id, id) #no hace el left join con mapping ya que mapping esta vacio
                    # y entonces no necesita hacer el cambio de grupo
      )
    )
  
  
  tidygraph::as_tbl_graph(igraph::graph_from_data_frame(edges,
                                                        vertices = node_tbl, directed = TRUE))
}


# Y con esas funciones ya corre correctmaente

library(punKEGGer)


kgml <- xml2::read_xml("https://rest.kegg.jp/get/hsa04014/kgml")

kgml <- fetch_kegg_kgml("hsa04014")

g <- combine_kegg_network_x(kgml)
g
