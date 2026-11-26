library(punKEGGer)


kgml <- xml2::read_xml("https://rest.kegg.jp/get/hsa04014/kgml")

kgml <- fetch_kegg_kgml("hsa04014")

g <- combine_kegg_network(kgml)
g

# Error in `dplyr::group_by()`:
#   ! Must group by variables found in `.data`.
# ✖ Column `meta_id` is not found.
# Run `rlang::last_trace()` to see where the error occurred.
