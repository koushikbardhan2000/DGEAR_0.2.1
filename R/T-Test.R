#' Function for t-Test Analysis
#' @param dataframe A matrix containing the cDNA microarray gene expression data
#' @param con A data frame or matrix containing the expression values for the control.
#' @param exp A data frame or matrix containing the expression values for the experiment.
#' @param alpha Value of significance level ranging from 0 to 1 (default = 0.05 states 5 \% significance).
#'
#' @return A data frame containing values for statistic score, p-values etc for each gene being tested.
#'
#' @export
#' @importFrom stats quantile
#' @importFrom stats t.test
#' @importFrom stats p.adjust
#' @importFrom stats na.omit
#' @examples
#' library(DGEAR)
#' data("gene_exp_data")
#' perform_t_test(dataframe = gene_exp_data, con1=1,con2=10,exp1=11,exp2=20)
perform_t_test <- function(dataframe, con1, con2, exp1, exp2, alpha = 0.05) {
  con= dataframe[,eval(con1:con2)]
  exp= dataframe[,eval(exp1:exp2)]
  con_m = rowMeans(con)
  exp_m = rowMeans(exp)
  
  xm2 <- as.numeric(quantile(dataframe, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (xm2[5] > 100) || (xm2[6]-xm2[1] > 50 && xm2[2] > 0)
  if (LogC) { #expmat2[which(expmat2 <= 0)] <- NaN #If there is any zero in the dataframe then, "Error in `[<-.data.frame`(`*tmp*`, which(expmat2 <= 0), value = NaN) : new columns would leave holes after existing columns", thus commented.
    dataframe <- log2(dataframe) #1
    con= dataframe[,eval(con1:con2)]#2
    exp= dataframe[,eval(exp1:exp2)]#2
    con_m = rowMeans(con)#3
    exp_m = rowMeans(exp)#3
    log2FC <- exp_m-con_m #4
  } else {log2FC <- exp_m-con_m
  }
  
  
  t_test_function <- function(i) {
    t = t.test(con[i, ], exp[i, ])
    return(c(statistic = t$statistic, p.value = t$p.value))
  }
  
  t_stat <- data.frame(ID=row.names(dataframe), t(sapply(1:nrow(dataframe), t_test_function)))
  t_stat$BH = p.adjust(t_stat$p.value, method = "BH")
  t_stat$fdr[t_stat$BH<=alpha]<- 1
  
  
  DEGs=t_stat$ID[t_stat$fdr == 1]
  DEGs= na.omit(DEGs)
  DEGs = as.data.frame(DEGs)
  colnames(DEGs) = "DEGs"
  return(list(Table = t_stat, DEGs = DEGs))
}
