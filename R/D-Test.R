#' Function for Dunnett's Test
#'
#' @param datafile A matrix containing the gene expression data
#' @param con A data frame or matrix containing the expression values for the control.
#' @param exp A data frame or matrix containing the expression values for the experiment.
#' @param alpha Value of significance level ranging from 0 to 1 (default = 0.05 states 5 \% significance).
#'
#' @return A data frame containing values for statistic score, p-values etc for each gene being tested.
#' @export
#' @importFrom DescTools DunnettTest
#' @importFrom stats quantile
#' @importFrom stats p.adjust
#' @importFrom stats na.omit
#' @examples
#' library(DGEAR)
#' data("gene_exp_data")
#' perform_dunnett_test(dataframe = gene_exp_data, con1=1,con2=10,exp1=11,exp2=20)
perform_dunnett_test <- function(dataframe, con1, con2, exp1, exp2, alpha = 0.05) {
  con= dataframe[,eval(con1:con2)]
  exp= dataframe[,eval(exp1:exp2)]
  con_m = rowMeans(con)
  exp_m = rowMeans(exp)
  
  xm2 <- as.numeric(quantile(dataframe, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (xm2[5] > 100) || (xm2[6]-xm2[1] > 50 && xm2[2] > 0)
  if (LogC) { #expmat2[which(expmat2 <= 0)] <- NaN #If there is any zero in the dataframe then, "Error in `[<-.data.frame`(`*tmp*`, which(expmat2 <= 0), value = NaN) : new columns would leave holes after existing columns", thus commented.
    dataframe <- log2(dataframe + 1) #1
    con= dataframe[,eval(con1:con2)] #2
    exp= dataframe[,eval(exp1:exp2)] #2
    con_m = rowMeans(con) #3
    exp_m = rowMeans(exp) #3
    log2FC <- exp_m-con_m #4
  } else {log2FC <- exp_m-con_m
  }
  
  
  # library(DescTools)
  group = factor(c(rep("con", length(con)), rep("tre", length(exp))))
  dataframe = t(dataframe)
  d_test_function <- function(x) {
    d = DescTools::DunnettTest(x, group)
    return(d$con[,4])
  }
  p.values = apply(dataframe, 2, d_test_function)
  dataframe = t(dataframe)
  d_stat = data.frame(ID = row.names(dataframe),log2FC, p.value = p.values)
  d_stat$BH = p.adjust(d_stat$p.value, method = "BH")
  d_stat$fdr = as.numeric(d_stat$BH<=alpha)
  
  DEGs=d_stat$ID[d_stat$fdr == 1]
  DEGs= na.omit(DEGs)
  DEGs = as.data.frame(DEGs)
  colnames(DEGs) = "DEGs"
  print(DEGs)
  return(list(Table = d_stat, DEGs = DEGs))
}
