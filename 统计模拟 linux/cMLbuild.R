# reinstall_cmlfamily.R
# 作用：卸载已安装的 cmlfamily，然后从本地源码目录重新安装（仅顺序，无并行）
pkg <- "cmlfamily"
# 如你的源码目录不在当前工作目录或名字不同，把下面改成实际路径
pkg_dir <- normalizePath("cmlfamily", mustWork = TRUE)

message(">>> 卸载并清理已安装的 '", pkg, "' ...")

# 1) 先从搜索路径分离并卸载命名空间（避免 Windows/DLL 占用）
if (paste0("package:", pkg) %in% search()) {
  try(detach(paste0("package:", pkg), unload = TRUE, character.only = TRUE, force = TRUE), silent = TRUE)
}
if (isNamespaceLoaded(pkg)) {
  try(unloadNamespace(pkg), silent = TRUE)
}

# 2) 尝试卸载已加载的 DLL（尤其是 Windows 下）
try({
  ip <- suppressWarnings(find.package(pkg, quiet = TRUE))
  if (length(ip) && file.exists(ip)) {
    dll <- file.path(ip, "libs", .Platform$r_arch, paste0(pkg, .Platform$dynlib.ext))
    if (!file.exists(dll)) dll <- file.path(ip, "libs", paste0(pkg, .Platform$dynlib.ext))
    if (file.exists(dll)) try(dyn.unload(dll), silent = TRUE)
  }
}, silent = TRUE)

# 3) 从所有库路径删除已安装版本，并清理残留的 00LOCK 目录
for (lib in .libPaths()) {
  if (dir.exists(file.path(lib, pkg))) {
    try(remove.packages(pkg, lib = lib), silent = TRUE)
  }
  lockdir <- file.path(lib, paste0("00LOCK-", pkg))
  if (dir.exists(lockdir)) unlink(lockdir, recursive = TRUE, force = TRUE)
}

message(">>> 安装依赖（若缺失）并从本地源码重装 ...")

# 4) 依赖：remotes/Rcpp（自动补装）
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp")

# 5) 重新生成 Rcpp 接口（若不是 Rcpp 包会自动忽略）
try(Rcpp::compileAttributes(pkg_dir), silent = TRUE)

# 6) 首选 remotes::install_local 从本地源码安装（无并行）
ok <- TRUE
tryCatch({
  remotes::install_local(pkg_dir, dependencies = TRUE, force = TRUE,
                         upgrade = "never", build = TRUE)
}, error = function(e) {
  ok <<- FALSE
  message("remotes::install_local 失败，回退到 base: R CMD INSTALL")
})

# 7) 失败时回退到 base 安装（无需 remotes）
if (!ok) {
  cmd <- paste("R CMD INSTALL --no-multiarch --preclean", shQuote(pkg_dir))
  status <- system(cmd)
  if (status != 0) stop("R CMD INSTALL 失败，状态码：", status)
}

# 8) 校验安装
suppressPackageStartupMessages(library(cmlfamily))
cat(">>> 已安装", pkg, "版本：", as.character(utils::packageVersion(pkg)),
    "\n>>> 源码路径：", pkg_dir, "\n", sep = "")