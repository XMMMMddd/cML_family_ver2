library(data.table)
library(dplyr)
library(MendelianRandomization)
path_exp <- "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz"
dt_exp <- as_tibble(fread(path_exp))
df_exp <- dt_exp %>%
  arrange(direct_log10_P) %>%
  filter(direct_log10_P > 8 &
           maternal_log10_P > 0 &
           paternal_log10_P > 0)
df_exp$maternal_log10_P
df_exp$paternal_log10_P

## 4) 对应的 OUTCOME 数据按 SNP 左连接并保持同序
path_out <- "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz"
dt_out <- as_tibble(fread(path_out))
df_out <- df_exp %>%
  dplyr::select(SNP) %>%
  left_join(dt_out, by = "SNP")   # 这样顺序与 df_exp 一致
