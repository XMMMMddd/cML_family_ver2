# 安装并加载 profvis
if (!require("profvis", quietly = TRUE)) {
  install.packages("profvis")
}
library(profvis)

# 生成交互式性能报告
profvis({
  triplet_family_simulation_once_robust()
})