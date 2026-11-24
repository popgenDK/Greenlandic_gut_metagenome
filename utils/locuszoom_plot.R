locusZoom_simp <- function(pval, pos, chr, w=1, main="LocusZoom", build=37, cexaxis=3, cexlab=3, cexmain=3, cex_gene=2.4, left_mtext_line=5, par_mar_mht=c(0.2, 6.2, 4, 8.3), par_mgp_mht=c(3,1,0), par_mar_gene=c(5.2,6.2,-0.1,8.3), par_mgp_gene=c(3,1,0), rs=c(), textw=FALSE, textw_yoff=0.2, remove_unnamed=TRUE, unname_list=c("LINC", "LOC"), gene_name_yoff=0.08){
    if(build==37 ){
        refGenes <- "refGeneHG19.gz"
    } else if(build==38){
        refGenes <- "refGeneHG38.gz"
    } else {
        stop("unknown build")
    }
    
    wN <- w[1]
    if(length(w)==1) {
        w = c(w)
    }

    xforrs = 0.03
    regsz = 1.2
    width=22
   
    rsqplus = 0.045
    rightylabxplus=0.05
    xmargin = 0.005
    blue="dodgerblue4"
  
    pval[is.na(pval)]<-1
     
    min.pos <- min(pos)/1e6
    max.pos <- max(pos)/1e6
    adj = 0

    bgcols <- rep("dodgerblue4", length(pval))
    bgcols[w] <- "#e22020"
    dotcex <- rep(1, length(pval))
    dotcex[w] <- 3
    ylim=c(0, max(-log10(pval))*1.1)

    nf <- layout(matrix(c(1,2), 2, 1, byrow=TRUE),heights=c(5.5,2.65),widths=c(8))
    par(mar=par_mar_mht, mgp=par_mgp_mht)
    plot(pos/1e6,-log10(pval), col="dodgerblue4", bg=bgcols,xaxs="i", yaxs="i",xlim=c(min.pos-adj,max.pos+adj),xaxt="n",xlab="",ylab="",ylim=ylim,pch=21, lwd=0.5, cex=dotcex,las=1,cex.axis=cexaxis)
    mtext(main, side=3, line=1, cex=cexmain)
    
    if(textw & all(w <= length(rs))){
        for(wN in w){
            segments((pos/1e6)[wN], (-log10(pval))[wN], ((pos+50000)/1e6)[wN], (-log10(pval))[wN]+textw_yoff, col="#e22020", lwd=1)
            text(((pos+50000)/1e6)[wN], (-log10(pval))[wN]+textw_yoff, rs[wN], cex=2, col="#e22020", adj=c(0, 1), xpd=TRUE)
        }
    }
    axis(2,ylim=c(0,15),col="black",label=FALSE,cex.axis=cexaxis)
    mtext(2,text=expression(paste("-l",og[10],"[",italic(P),"]")),line=left_mtext_line,cex=cexlab)
    abline(h=-log10(5e-8), col="black", lwd=3, lty=2)
    abline(h=-log10(5e-11), col="#1868b8", lwd=3, lty=2)
    abline(v=(pos/1e6)[wN], col="#e22020", lwd=2, lty=2)


    dat<-read.table(refGenes,as.is=T,head=T,comment.char="")
    xx2 = dat[dat[,"chrom"]==paste("chr",chr,sep="") & dat[,"cdsStart"]<max.pos*1e6 & dat[,"cdsEnd"] >min.pos*1e6,]
    if(remove_unnamed){
        xx2 <- xx2[!grepl(paste0("^", unname_list, collapse="|"), xx2$name2), ]
    }

    start = xx2$txStart #casia. this column is needed in the refgene file
    end   = xx2$txEnd #casia. this column is needed in the refgene file
    nams  = xx2$name2 #casia. this column is needed in the refgene file
    cnts  = xx2$exonCount #casia. this column is needed in the refgene file but you can have all as NA


    par(mar=par_mar_gene, mgp=par_mgp_gene)
    plot(c(0,0),c(0,0),type="n",xlim=c(min.pos-adj,max.pos+adj),ylim=c(-0.8,0.1),xlab="",xaxs="i",yaxt='n',ylab="",main="",cex.lab=2.6,cex.axis=cexaxis)
    mtext(1,text=paste("Position (Mb) on chromosome ",chr,sep=""),line=6,cex=cexlab)
    abline(v=(pos/1e6)[wN], col="#e22020", lwd=2, lty=2)

    ord <- order(start)
    start    <- start[ord]
    end      <- end[ord]
    exoncnts <- cnts[ord]
    nams     <- nams[ord]
    keep <- !duplicated(nams)
    start    <- start[keep]
    end      <- end[keep]
    exoncnts <- cnts[keep]
    nams     <- nams[keep]
    ord <- ord[keep]
    he       <- rep(c(0,-0.18,-0.36,-0.54,-0.72),100)[1:length(nams)]-0.05
    if(length(start)>0){
        segments(start/1e6, he, end/1e6, he, lwd=2)
        keep = !duplicated(nams)
        sapply(1:sum(keep),function(x){
            fontsize <- ifelse(end[keep][x]>pos[wN] && start[keep][x]<pos[wN], cex_gene*0.7, cex_gene*0.4)
            text((end[keep][x]+start[keep][x])/2e6,he[keep][x]+gene_name_yoff,bquote(italic(.(nams[keep][x]))),cex=fontsize, xpd=TRUE)}
        )
        estart = as.numeric(unlist(sapply(xx2$exonStarts[ord],function(y){strsplit(y,",")[[1]]})))/1e6
        eend = as.numeric(unlist(sapply(xx2$exonEnds[ord],function(y){strsplit(y,",")[[1]]})))/1e6
        rect(estart,rep(he,xx2$exonCount[ord])-0.01,eend, rep(he,xx2$exonCount[ord])+0.01,col="black")
    }
}


