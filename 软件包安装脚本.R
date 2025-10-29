# R 包安装脚本
#
# 功能：
# 1. 定义需要安装的 R 包列表。
# 2. 检查列表中的每个包是否已经安装。
# 3. 如果包未安装，则进行安装。
# 4. 最后，加载所有需要的包。

# --- 步骤 1: 定义需要安装的包列表 ---
packages_to_install <- c(
  "ggplot2",
  "dplyr",
  "stringr",
  "patchwork",
  "grid",
  "cowplot",
  "digest",
  "RhpcBLASctl",
  "data.table",
  "future.apply",
  "future",
  "devtools",
  "MendelianRandomization"
)

# --- 步骤 2: 检查并安装尚未安装的包 ---

# 获取本地已安装的包列表
installed_packages <- rownames(installed.packages())

# 找出尚未安装的包
missing_packages <- packages_to_install[!packages_to_install %in% installed_packages]

# 如果有尚未安装的包，则进行安装
if (length(missing_packages) > 0) {
  cat("发现以下尚未安装的包，正在进行安装:\n")
  print(missing_packages)
  install.packages(missing_packages)
} else {
  cat("所有需要的包均已安装。\n")
}

# --- 步骤 3: 加载所有包 ---
# 使用 lapply 函数依次加载列表中的所有包
cat("\n正在加载所有包...\n")
lapply(packages_to_install, library, character.only = TRUE)

cat("\n脚本执行完毕，所有包已成功加载！\n")
