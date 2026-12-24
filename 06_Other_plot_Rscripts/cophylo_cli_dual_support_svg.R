#!/usr/bin/env Rscript
# 通用对向树: 自动读取分组, 删除非共有 tip, 保留剩余节点支持率
# 依赖: ape, phytools

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || any(args %in% c('--help', '-h'))) {
  cat('用法:\n  Rscript cophylo_cli_side_digits.R --left A.tre --right B.tre --groups groups.csv --out result.pdf [选项]\n',
      '选项: --prune-unmatched (默认) | --keep-unmatched; --width 12; --height auto;\n',
      '      --fsize 0.45; --link-width 3; --tree-width 1; --alpha 0.5;\n',
      '      --link-type curved|straight; --edge-length unit|original; --font Arial; --strict-groups\n',
      '      --branch-color clade|terminal|none (default clade)\n',
      '      --branch-alpha 1; --mixed-color #666666\n',
      '      --tip-stub-color group|black|none (default group); --tip-width auto|number\n',
      '      --show-support (default off); --support-size 0.40; --support-digits 2\n',
      '      --support-digits-left 3; --support-digits-right 2 (overrides shared digits per side)\n',
      '      --support-min 0; --support-max Inf (strict <); --support-side both|left|right; --support-scale raw|percent\n',
      '      --support-min-left/-right ; --support-max-left/-right (overrides shared limits per side)\n',
      '      --support-color #222222; --include-root-support (default off)\n',sep='')
  quit(status=0)
}
values <- list(left=NULL, right=NULL, groups=NULL, out=NULL,
               width='12', height='auto', fsize='0.45',
               `link-width`='3', `tree-width`='1', alpha='0.5',
               `link-type`='curved', `edge-length`='unit', font='Arial',
               `branch-color`='clade', `branch-alpha`='1', `mixed-color`='#666666',
               `tip-stub-color`='group', `tip-width`='auto',
               `show-support`=FALSE, `support-size`='0.40', `support-digits`='2',
               `support-digits-left`='inherit', `support-digits-right`='inherit',
               `support-min`='0', `support-max`='Inf',
               `support-min-left`='inherit', `support-min-right`='inherit',
               `support-max-left`='inherit', `support-max-right`='inherit',
               `support-side`='both', `support-scale`='raw',
               `support-color`='#222222', `include-root-support`=FALSE,
               `prune-unmatched`=FALSE, `keep-unmatched`=FALSE,
               `strict-groups`=FALSE)
flags <- c('prune-unmatched','keep-unmatched','strict-groups',
           'show-support','include-root-support')
i <- 1L
while (i <= length(args)) {
  token <- args[i]
  if (!startsWith(token, '--')) stop('无法识别参数: ', token)
  bits <- strsplit(sub('^--','',token), '=', fixed=TRUE)[[1]]
  key <- bits[1]
  if (!key %in% names(values)) stop('未知参数: --',key)
  if (key %in% flags) {
    if (length(bits)>1) stop('标记参数不需要值: --',key)
    values[[key]] <- TRUE
  } else if (length(bits)>1) {
    values[[key]] <- paste(bits[-1], collapse='=')
  } else {
    i <- i + 1L
    if (i>length(args) || startsWith(args[i], '--')) stop('参数缺少值: --', key)
    values[[key]] <- args[i]
  }
  i <- i + 1L
}
if (isTRUE(values[['prune-unmatched']]) && isTRUE(values[['keep-unmatched']]))
  stop('--prune-unmatched 和 --keep-unmatched 不能同时使用')
for (name in c('left','right','groups','out'))
  if (is.null(values[[name]])) stop('缺少必填参数 --',name)
for (name in c('left','right','groups'))
  if (!file.exists(values[[name]])) stop('文件不存在: ', values[[name]])
for (name in c('width','fsize','link-width','tree-width','alpha','branch-alpha',
               'support-size','support-min')) {
  z <- suppressWarnings(as.numeric(values[[name]]))
  if (!is.finite(z)) stop('数值参数无效: --',name)
  values[[name]] <- z
}
if (values$alpha<0 || values$alpha>1) stop('--alpha 必须为 0~1')
if (values[['branch-alpha']]<0 || values[['branch-alpha']]>1) stop('--branch-alpha 必须为 0~1')
if (values$width<=0 || values$fsize<=0 || values[['link-width']]<=0 || values[['tree-width']]<=0 || values[['support-size']]<=0)
  stop('尺寸、线宽、字号必须大于0')
if (values[['support-min']]<0) stop('--support-min 不能小于0')
# 上限为严格小于；Inf 表示不设上限。与 --support-min 原始数值尺度一致。
values[['support-max']] <- suppressWarnings(as.numeric(values[['support-max']]))
if (is.na(values[['support-max']]) || values[['support-max']] <= values[['support-min']])
  stop('--support-max 必须大于 --support-min（例如支持率 0~1 时设 1；0~100 时设 100）')

# 左、右树可独立使用不同支持率尺度。没有提供侧别参数时继承统一阈值。
support_limits <- list()
for (side in c('left', 'right')) {
  lower_key <- paste0('support-min-', side)
  upper_key <- paste0('support-max-', side)
  lower <- if (identical(values[[lower_key]], 'inherit')) {
    values[['support-min']]
  } else suppressWarnings(as.numeric(values[[lower_key]]))
  upper <- if (identical(values[[upper_key]], 'inherit')) {
    values[['support-max']]
  } else suppressWarnings(as.numeric(values[[upper_key]]))
  if (is.na(lower) || !is.finite(lower) || lower < 0 ||
      is.na(upper) || upper <= lower) {
    stop('无效的 ', side, ' 树支持率区间；应满足 0 <= min < max')
  }
  support_limits[[side]] <- c(min=lower, max=upper)
}

# 统一小数位数；左右可单独覆盖。0~10 的整数。
validate_digits <- function(value, option) {
  z <- suppressWarnings(as.numeric(value))
  if (length(z) != 1L || !is.finite(z) || z < 0 || z > 10 || z != floor(z))
    stop(option, ' 必须是 0~10 的整数')
  as.integer(z)
}
values[['support-digits']] <- validate_digits(values[['support-digits']], '--support-digits')
support_digits <- list()
for (side in c('left', 'right')) {
  key <- paste0('support-digits-', side)
  support_digits[[side]] <- if (identical(values[[key]], 'inherit')) {
    values[['support-digits']]
  } else {
    validate_digits(values[[key]], paste0('--', key))
  }
}
if (!values[['support-side']] %in% c('both','left','right')) stop('--support-side 只支持 both|left|right')
if (!values[['support-scale']] %in% c('raw','percent')) stop('--support-scale 只支持 raw|percent')
tryCatch(grDevices::col2rgb(values[['support-color']]),
         error=function(e) stop('无效的 --support-color: ',values[['support-color']]))
if (!identical(values$height,'auto')) {
  values$height <- as.numeric(values$height)
  if (!is.finite(values$height) || values$height <= 0) stop('无效的 --height')
}
if (!values[['link-type']] %in% c('curved','straight')) stop('无效的 --link-type')
if (!values[['edge-length']] %in% c('unit','original')) stop('无效的 --edge-length')
if (!values[['branch-color']] %in% c('clade','terminal','none')) stop('无效的 --branch-color')
if (!values[['tip-stub-color']] %in% c('group','black','none')) stop('--tip-stub-color 仅支持 group|black|none')
if (!identical(values[['tip-width']], 'auto')) {
  values[['tip-width']] <- suppressWarnings(as.numeric(values[['tip-width']]))
  if (!is.finite(values[['tip-width']]) || values[['tip-width']] <= 0) stop('--tip-width 必须大于0或为auto')
} else values[['tip-width']] <- values[['tree-width']]
tryCatch(grDevices::col2rgb(values[['mixed-color']]),
  error=function(e) stop('无效的 --mixed-color: ', values[['mixed-color']]))
if (!grepl('\\.(pdf|svg)$',values$out,ignore.case=TRUE)) stop('--out 应以 .pdf 或 .svg 结尾')
if (!nzchar(values$font)) stop('--font 不能为空')
for (pkg in c('ape','phytools'))
  if (!requireNamespace(pkg,quietly=TRUE)) stop('缺少 R 包: ',pkg)

read_tree <- function(path) {
  tr <- ape::read.tree(path)
  if (!inherits(tr,'phylo') || inherits(tr,'multiPhylo')) stop('每个文件只能含一棵 Newick 树: ',path)
  if (anyDuplicated(tr$tip.label)) stop('树中存在重复 tip 名称: ',path)
  if (anyNA(tr$tip.label) || any(!nzchar(tr$tip.label))) stop('树中存在空 tip 名称: ',path)
  tr
}
left <- read_tree(values$left)
right <- read_tree(values$right)
common <- sort(intersect(left$tip.label,right$tip.label))
left_only <- sort(setdiff(left$tip.label,common))
right_only <- sort(setdiff(right$tip.label,common))
if (length(common)<3) stop('共同 tip 少于3个，无法可靠绘制；检查树名是否一致')
cat(sprintf('左树 %d tip；右树 %d tip；共有 %d；左独有 %d；右独有 %d\n',
  length(left$tip.label),length(right$tip.label),length(common),length(left_only),length(right_only)))

# CSV: 可为 tip,group 或 order,family,group 或附加 color 列
info <- read.csv(values$groups,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding='UTF-8-BOM')
names(info) <- tolower(trimws(names(info)))
if (!'group' %in% names(info)) stop('分组 CSV 缺少 group 列')
keycols <- intersect(c('tip','order','family'), names(info))
if (!length(keycols)) stop('分组 CSV 必须有 tip/order/family 列中的至少一列')
group_of <- character(0)
custom_cols <- character(0)
for (r in seq_len(nrow(info))) {
  group <- trimws(as.character(info$group[r]))
  if (is.na(group) || !nzchar(group)) next
  for (col in keycols) {
    key <- trimws(as.character(info[[col]][r]))
    if (is.na(key) || !nzchar(key)) next
    if (key %in% names(group_of) && group_of[[key]] != group)
      stop('同一 tip 对应多个分组: ',key)
    group_of[key] <- group
  }
  if ('color' %in% names(info)) {
    color <- trimws(as.character(info$color[r]))
    if (!is.na(color) && nzchar(color)) {
      tryCatch(grDevices::col2rgb(color),error=function(e) stop('无效的颜色: ',color))
      if (group %in% names(custom_cols) && custom_cols[[group]]!=color)
        stop('同一分组存在不同颜色: ',group)
      custom_cols[group] <- color
    }
  }
}
groups <- unname(group_of[common]); names(groups) <- common
absent <- is.na(groups) | !nzchar(groups)
if (all(absent)) stop('分组 CSV 与两树共有 tip 完全无法匹配')
if (any(absent) && values[['strict-groups']])
  stop('分组 CSV 缺少 ',sum(absent),' 个共有 tip；请补充或去掉 --strict-groups')
if (any(absent)) {
  warning(sum(absent),' 个共有 tip 没有分组，显示为灰色')
  groups[absent] <- 'Unassigned'
}
base <- c(Hornworts='#560406',Liverworts='#F8951E',Mosses='#5FBEA1',Unassigned='#999999')
used <- sort(unique(groups))
extra <- setdiff(used,names(base))
if (length(extra)) base <- c(base,setNames(grDevices::hcl.colors(length(extra),'Dark 3'),extra))
base[names(custom_cols)] <- custom_cols
# --keep-unmatched 时也可能有只有一侧树存在、但 CSV 已知分组的 tip
all_groups <- unique(na.omit(unname(group_of[union(left$tip.label, right$tip.label)])))
missing_colors <- setdiff(all_groups, names(base))
if (length(missing_colors)) base <- c(base, setNames(grDevices::hcl.colors(length(missing_colors),'Dark 3'), missing_colors))
colors <- base[used]

prune <- !values[['keep-unmatched']]
if (prune) {
  if (length(left_only)) left <- ape::drop.tip(left,left_only)
  if (length(right_only)) right <- ape::drop.tip(right,right_only)
}
# 修剪后保留节点标签，只有被压缩/删除的内部节点标签会消失
if (values[['edge-length']]=='unit') {
  left$edge.length <- rep(1,nrow(left$edge))
  right$edge.length <- rep(1,nrow(right$edge))
} else if (is.null(left$edge.length) || is.null(right$edge.length)) {
  stop('树缺少枝长，请使用 --edge-length unit')
}

outdir <- dirname(values$out)
if (!dir.exists(outdir)) dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
prefix <- sub('\\.(pdf|svg)$','',values$out,ignore.case=TRUE)
write_tsv <- function(df,path) write.table(df,path,sep='\t',row.names=FALSE,quote=FALSE,na='')
write_tsv(data.frame(tip=common,group=groups,color=unname(base[groups])),paste0(prefix,'.matched.tsv'))
unmatched <- data.frame(side=c(rep('left_only',length(left_only)),rep('right_only',length(right_only))),
                        tip=c(left_only,right_only))
write_tsv(unmatched,paste0(prefix,'.unmatched.tsv'))
write_tsv(if (prune) unmatched else unmatched[FALSE,,drop=FALSE],paste0(prefix,'.removed_tips.tsv'))
write_tsv(data.frame(group=used,color=unname(colors)),paste0(prefix,'.colors.tsv'))
ape::write.tree(left,file=paste0(prefix,'.left_',if(prune)'pruned' else 'original','.tre'))
ape::write.tree(right,file=paste0(prefix,'.right_',if(prune)'pruned' else 'original','.tre'))

assoc <- cbind(common,common)
cp <- phytools::cophylo(left,right,assoc=assoc,rotate=TRUE)
# 按每个内部节点所有后代 tip 的分组给枝条上色。
# edge.col 必须按 cophylo() 已旋转后的树的 edge 行顺序赋值。
make_edge_colors <- function(tree, group_map, palette, mode='clade', mixed='#666666', alpha=1) {
  n_edge <- nrow(tree$edge)
  mixed_col <- grDevices::adjustcolor(mixed, alpha.f=alpha)
  if (mode == 'none') return(rep(mixed_col, n_edge))

  n_tip <- length(tree$tip.label)
  n_total <- n_tip + tree$Nnode
  tip_group <- unname(group_map[tree$tip.label])
  tip_group[is.na(tip_group) | !nzchar(tip_group)] <- 'Unassigned'

  # postorder 从末梢往根遍历，只有全部后代属同一分组的分支才着色
  node_state <- rep(NA_character_, n_total)
  node_state[seq_len(n_tip)] <- tip_group
  mixed_tag <- '..MIXED_COPHYLO_INTERNAL..'
  if (any(tip_group == mixed_tag)) stop('group 名称与内部保留字冲突')
  if (mode == 'clade') {
    post_edges <- ape::reorder.phylo(tree, order='postorder')$edge
    for (i in seq_len(nrow(post_edges))) {
      parent <- post_edges[i,1]
      child <- post_edges[i,2]
      child_state <- node_state[child]
      if (is.na(child_state)) stop('内部错误：后序遍历无法确定子节点分组')
      if (is.na(node_state[parent])) {
        node_state[parent] <- child_state
      } else if (node_state[parent] != child_state) {
        node_state[parent] <- mixed_tag
      }
    }
  }

  edge_state <- node_state[tree$edge[,2]]
  if (mode == 'terminal') edge_state[tree$edge[,2] > n_tip] <- mixed_tag
  edge_colors <- unname(palette[edge_state])
  edge_colors[edge_state == mixed_tag | is.na(edge_colors)] <- mixed
  grDevices::adjustcolor(edge_colors, alpha.f=alpha)
}

# 包括独有 tip 在内（当启用 --keep-unmatched 时）
all_group_map <- group_of
left_right_tips <- union(cp$trees[[1]]$tip.label, cp$trees[[2]]$tip.label)
unk <- setdiff(left_right_tips, names(all_group_map))
if (length(unk)) all_group_map[unk] <- 'Unassigned'

branch_cols <- list(
  left=make_edge_colors(cp$trees[[1]], all_group_map, base,
                        mode=values[['branch-color']], mixed=values[['mixed-color']],
                        alpha=values[['branch-alpha']]),
  right=make_edge_colors(cp$trees[[2]], all_group_map, base,
                         mode=values[['branch-color']], mixed=values[['mixed-color']],
                         alpha=values[['branch-alpha']])
)
if (length(branch_cols$left) != nrow(cp$trees[[1]]$edge) ||
    length(branch_cols$right) != nrow(cp$trees[[2]]$edge))
  stop('分支颜色与树的 edge 行数不一致')

# 连线颜色严格按 cophylo 中 assoc 的排列顺序对齐
col_links <- grDevices::adjustcolor(unname(base[groups[cp$assoc[,1]]]),alpha.f=values$alpha)
height <- if (identical(values$height,'auto')) max(7,min(60,2+length(common)*0.19)) else values$height
is_svg <- grepl('\\.svg$', values$out, ignore.case=TRUE)
if (is_svg) {
  if (!requireNamespace('svglite', quietly=TRUE)) {
    stop('缺少 svglite 包；安装: Rscript -e \'install.packages("svglite")\'')
  }
  # SVG 中保持文本可编辑；避免强制拉伸每个文本对象的字宽
  svglite::svglite(file=values$out, width=values$width,
                   height=height, bg='white', fix_text_size=FALSE)
} else {
  if (!capabilities('cairo')) {
    stop('本 R 环境不支持 Cairo PDF。为避免输出时静默替换字体，请使用支持 Cairo 的 R。')
  }
  grDevices::cairo_pdf(values$out, width=values$width, height=height,
                       family=values$font)
}
# 绘图支持率始终使用 cophylo 旋转后的树：cp$trees[[1/2]]。
# 对普通 ASTRAL 的数值 node.label 生效。根节点默认不显示支持率。
support_summary <- data.frame(
  side=character(), nodes=integer(), numerical_support=integer(),
  above_threshold=integer(), drawn=integer(),
  min_threshold=numeric(), max_threshold=numeric(), stringsAsFactors=FALSE
)

add_support <- function(tree, side) {
  n_tip <- length(tree$tip.label)
  n_node <- tree$Nnode
  lower <- support_limits[[side]][['min']]
  upper <- support_limits[[side]][['max']]
  lab <- tree$node.label
  if (is.null(lab) || !length(lab)) {
    warning(side, ' 树没有 node.label；请确认 Newick 是否包含 ASTRAL 支持率')
    return(data.frame(side=side,nodes=n_node,numerical_support=0L,
                      above_threshold=0L,drawn=0L,
                      min_threshold=lower,max_threshold=upper))
  }
  if (length(lab)!=n_node)
    stop(side,' 树 node.label 的长度与 Nnode 不一致，停止以防止支持率错位')
  numeric_lab <- suppressWarnings(as.numeric(lab))
  valid <- !is.na(numeric_lab) & is.finite(numeric_lab) &
    !is.na(lab) & nzchar(trimws(lab))
  # 节点标签未必都是数字；ASTRAL 可能输出复合注释，避免错误解读。
  if (any(!valid & !is.na(lab) & nzchar(trimws(lab))))
    warning(side,' 树中有 ',sum(!valid & !is.na(lab) & nzchar(trimws(lab))),
            ' 个非数值节点标签，已跳过（可检查 ASTRAL Newick 的标签格式）')
  selected <- which(valid & numeric_lab >= lower & numeric_lab < upper)
  above <- length(selected)
  if (!values[['include-root-support']]) selected <- setdiff(selected, 1L)
  if (length(selected)) {
    number_to_show <- numeric_lab[selected]
    if (values[['support-scale']]=='percent') number_to_show <- 100*number_to_show
    labels_to_show <- formatC(number_to_show,format='f',
                              digits=support_digits[[side]])
    # 匹配 cp$trees 中的节点编号：Ntip + node.label 的下标。
    phytools::nodelabels.cophylo(
      text=labels_to_show, node=n_tip+selected,
      which=side, frame='none',
      cex=values[['support-size']], col=values[['support-color']],
      adj=if (side=='left') c(1.05,-0.4) else c(0,1.4)
    )
  }
  data.frame(side=side,nodes=n_node,numerical_support=sum(valid),
             above_threshold=above,drawn=length(selected),
             min_threshold=lower,max_threshold=upper)
}

# phytools::phylogram() 把 edge.col 用于真实树枝，但 tip 到对齐文字前的延伸线
# 是独立画的黑线，不受 edge.col 控制。这里禁用其默认线，再依据 tip 的末端边着色。
# 位置公式与 phytools 源码中的 h+tip.len*range 一致。
paint_colored_tip_extensions <- function(tree, side, edge_colors, fsize,
                                         line_width, stub_mode='group', part=0.4) {
  if (stub_mode == 'none') return(invisible(NULL))
  plot_env <- get('.PlotPhyloEnv', envir=asNamespace('ape'))
  plotted <- get('last_plot.cophylo', envir=plot_env)
  pp <- plotted[[if (side == 'left') 1L else 2L]]
  n <- length(tree$tip.label)
  edge_index <- match(seq_len(n), tree$edge[, 2])
  if (anyNA(edge_index)) stop(side, ': 某些 tip 无末端边，无法着色')
  if (length(pp$xx) < n || length(pp$yy) < n)
    stop(side, ': plot坐标与树tip数量不匹配')

  # phytools 绘图时会把标签里的 '_' 替换为 ' '
  labels <- gsub('_', ' ', tree$tip.label, fixed=TRUE)
  label_width <- fsize * graphics::strwidth(labels)
  direction <- if (side == 'left') 1 else -1
  x_to <- direction * (part - 0.5 - label_width)
  x_from <- pp$xx[seq_len(n)]
  y <- pp$yy[seq_len(n)]
  cols <- if (stub_mode == 'black') rep('black', n) else edge_colors[edge_index]
  graphics::segments(
    x0=x_from, y0=y, x1=x_to, y1=y,
    col=cols, lwd=line_width, lty=1, lend=2
  )
  invisible(NULL)
}

tryCatch({
  graphics::par(family=values$font)
  plot(cp,link.type=values[['link-type']],link.lwd=values[['link-width']],
       link.lty='solid',link.col=col_links,edge.col=branch_cols,lwd=values[['tree-width']],
       tip.lwd=0,pts=FALSE,tip.lty=1,fsize=values$fsize,ftype='reg',part=0.4)
  # 重绘 phytools 原先独立绘制、且始终为黑色的 tip 延伸线
  paint_colored_tip_extensions(cp$trees[[1]], 'left', branch_cols$left,
    values$fsize, values[['tip-width']], values[['tip-stub-color']])
  paint_colored_tip_extensions(cp$trees[[2]], 'right', branch_cols$right,
    values$fsize, values[['tip-width']], values[['tip-stub-color']])
  if (values[['show-support']]) {
    if (values[['support-side']] %in% c('both','left'))
      support_summary <- rbind(support_summary,add_support(cp$trees[[1]],'left'))
    if (values[['support-side']] %in% c('both','right'))
      support_summary <- rbind(support_summary,add_support(cp$trees[[2]],'right'))
  }
},finally=grDevices::dev.off())
if (values[['show-support']]) {
  write_tsv(support_summary,paste0(prefix,'.support_summary.tsv'))
  print(support_summary,row.names=FALSE)
  if (sum(support_summary$drawn)==0)
    warning('没有绘制任何支持率；检查输入树的 node.label 格式和 --support-min 阈值')
}
cat('完成! 矢量文件: ',values$out,'\n',sep='')
cat('请求字体: ', values$font, '（SVG检查字体属性；PDF用 pdffonts 核实）\n', sep='')
cat('已生成匹配表、删除清单、分组颜色表以及修剪后的 Newick 树。\n')

cat('分支着色方式: ', values[['branch-color']], ' (alpha=', values[['branch-alpha']], ')\n', sep='')

if (values[['show-support']]) {
  cat('节点支持率图层已启用（原始数值尺度，右端不包含）：\n')
  for (side in c('left', 'right')) {
    cat('  ', side, ': [', support_limits[[side]][['min']], ', ',
        support_limits[[side]][['max']], '), digits=', support_digits[[side]], '\n', sep='')
  }
  cat('支持率绘制在 cophylo 旋转后对应的节点上。\n')
}

cat('末端延伸线: ', values[['tip-stub-color']], ' (width=',values[['tip-width']],')\n',sep='')
