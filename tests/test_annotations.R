# 从仓库根目录运行，网络响应完全模拟。
source("tools/fetch_uniprot_annotations_v2.3.1.R")
source("app/R/analysis_core.R", encoding = "UTF-8")
root <- tempfile()
dir.create(root)
fails <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected ", pattern, ", got ", msg)
}
stopifnot(identical(unname(vapply(c("", NA, "broken", "TRANSMEM 7..3", "2..9; bad",
  'TRANSMEM 1..3; /note="Helical; Name=1"; TRANSMEM P01234-2:7..9'), count_tm, integer(1))),
  c(0L, NA_integer_, NA_integer_, NA_integer_, NA_integer_, 2L)),
  identical(unname(mapply(subcell_class, c("mitochondrial membrane", "nuclear membrane",
  "cytosol", "", "secreted", NA), c(1, 1, 0, 1, 0, NA))),
  c("Mitochondria","Nucleus","Cytoplasm","Membrane","Other","Unknown")))
mock <- function(release = "R1", second = release, total = "2", loop = FALSE) {
  function(url) {
    first <- !endsWith(url, "/page2")
    h <- list("X-UniProt-Release" = if (first) release else second, "X-Total-Results" = total)
    if (first || loop) h$link <- '<https://rest.uniprot.org/page2>; rel="next"'
    list(headers = h, text = paste0("Entry\tEntry Name\tProtein names\tSequence\tSubcellular location [CC]\tTransmembrane\n",
      if (first) "001\tA\tAlpha\tACXDE\tNucleus\t\n" else "002\tB\tBeta\tACDEF\t\tbroken\n"))
  }
}
# CMD 和命令行共用参数处理、生成及防覆盖逻辑。
answers <- textConnection(c("bad", "559292", "", "", "559292", "2", "n"))
defaults <- prompt_options(answers, root)
compact <- prompt_options(answers, root)
close(answers)
stopifnot(identical(defaults[c(1,3,4)], c("559292","reviewed","yes")),
          identical(compact[c(3,4)], c("all","no")))
full_path <- generate_table(defaults, mock())
short_path <- generate_table(compact, mock())
next_path <- generate_table(compact, mock())
full <- read_phys_annotation(full_path)
short <- read_phys_annotation(short_path)
stopifnot(identical(setdiff(names(full), names(short)), c("Sequence","SubcellularLocation","Transmembrane")),
          identical(full[setdiff(names(short), c("ReviewedOnly","Query"))],
                    short[setdiff(names(short), c("ReviewedOnly","Query"))]),
          endsWith(next_path, "_1.csv"), file.exists(short_path))
fails(generate_table(c("1",short_path,"all","invalid"), mock()),"TAXID")
a <- download_annotations("559292", TRUE, mock())
b <- download_annotations("12345", FALSE, mock(""))
stopifnot(all(a$Query == "taxonomy_id:559292 AND reviewed:true"), all(b$Query == "taxonomy_id:12345"),
          all(b$UniProtRelease == "Unknown"), all(a$UniProtReleaseDate == "Unknown"),
          a$Sequence[1] == "ACXDE", a$Length[1] == 4, all(is.finite(c(a$MW,a$pI,a$GRAVY))),
          identical(a$TMStatus, c("valid", "parse_failed")))
fails(download_annotations("1", TRUE, mock(second = "R2")), "Inconsistent")
fails(download_annotations("1", TRUE, mock(total = "3")), "Incomplete")
fails(download_annotations("1", TRUE, mock(loop = TRUE)), "Repeated")
fails(download_annotations("1", TRUE, function(url) list(headers=list(), text="")), "Empty")
fails(download_annotations("1", TRUE, function(url) {
  page <- mock()(url)
  page$text <- sub("Nucleus\t", "Nucleus", page$text, fixed=TRUE)
  page
}), "Incomplete UniProt TSV")
fails(download_annotations("0", TRUE, mock()), "TAXID")
path <- file.path(root, "test.csv")
fwrite(a, path)
check <- function(path, ids, name, denom) {
  d <- file.path(root, name)
  res <- run_physicochemical(list(A = c(ids, ids[1], "unmatched")), path, d)
  tm <- fread(file.path(d, "TM_helices_category_proportions.csv"))
  loc <- fread(file.path(d, "Subcellular_class_counts.csv"))
  stopifnot(nrow(res$data) == length(ids)+1, res$coverage$Matched_Proteins == length(ids),
            is.na(tail(res$data$TM_helices,1)), all(tm$denominator == denom),
            all(loc$denominator == length(ids)), abs(sum(loc$proportion)-1)<1e-9,
            "Unknown" %in% loc$Subcellular_class, tm[TM_category=="0",protein_count] > 0)
  pdfs <- list.files(d, pattern = "pdf$", full.names = TRUE)
  stopifnot(setequal(res$pdfs,pdfs), all(file.exists(res$csvs)), length(pdfs)==6, all(file.size(pdfs)>1000))
  if (requireNamespace("pdftools", quietly=TRUE))
    stopifnot(all(vapply(pdfs, function(f) pdftools::pdf_info(f)$pages == 1, logical(1))))
  if (requireNamespace("pdftools", quietly=TRUE)) {
    labels <- pdftools::pdf_text(file.path(d, "Subcellular_class_distribution.pdf"))
    stopifnot(grepl("Unknown",labels))
    if (name == "private") stopifnot(grepl("Private class",labels))
  }
  message("PASS ",name)
}
check(path, c("001","002"), "generated", 1)
x <- read_phys_annotation("docs/annotation_template.csv")
stopifnot(identical(x,read_phys_annotation("docs/annotation_template.tsv")))
x$Subcellular_class[1] <- "Private class"
x$Group <- "extra"
x$TM_helices[3] <- 0
x$TMStatus <- c("valid","valid","parse_failed")
fwrite(x,path)
check(path,x$Accession,"private",2)
y <- x
y$TM_helices <- NA_real_
fwrite(y,path)
again <- run_physicochemical(list(A=x$Accession),path,file.path(root,"private"))
stopifnot(!any(grepl("TM_helices",c(again$pdfs,again$csvs))))
x$AnnotationStatus <- c("ok","ok","not_found_in_uniprot")
fwrite(x,path)
stopifnot(nrow(read_phys_annotation(path)) == 2)
invalid <- function(z, pattern) { fwrite(z,path); fails(read_phys_annotation(path),pattern) }
invalid(rbind(x,x[1,]),"Duplicate")
invalid(transform(x, Accession=" "),"Blank")
invalid(x[,-1],"missing columns")
invalid(transform(x, TM_helices=1.2),"Invalid TM")
invalid(transform(x, GRAVY="abc"),"Invalid GRAVY")
invalid(transform(x, Length=0),"Invalid Length")
invalid(transform(x, MW=Inf),"Invalid MW")
invalid(transform(x, pI=15),"Invalid pI")
for (f in list.files("app/annotations",pattern="csv$",full.names=TRUE)) {
  z <- read_phys_annotation(f)
  stopifnot(length(unique(z$Subcellular_class))==6, all(z$UniProtRelease=="Unknown"),
            all(z$TM_helices==vapply(ifelse(is.na(z$Transmembrane),"",z$Transmembrane),count_tm,integer(1),USE.NAMES=FALSE)),
            all(z$Subcellular_class==mapply(subcell_class,z$SubcellularLocation,z$TM_helices,USE.NAMES=FALSE)))
  ids <- z$Accession[unique(c(which(!duplicated(z$Subcellular_class)),1:30))]
  check(f,ids,basename(f),length(ids))
}
cat("PASS annotation suite\n")
