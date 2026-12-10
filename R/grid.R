somgrid <- function(xdim,ydim,topo=c("rectangular", "hexagonal"),with.dist=TRUE) {
    topo <- match.arg(topo)
    if(xdim == 1) {
        tmp <- xdim
        xdim <- ydim
        ydim <- tmp
    }
    x <- seq(from=1,by=1,length.out=xdim)
    if(topo=="hexagonal" && ydim > 1) {
        y <- rev(seq(from=1,by=sqrt(3)/2,length.out=ydim))
    } else {
        y <- rev(seq(from=1,by=1,length.out=ydim))
    }
    pts <- as.matrix(expand.grid(x = x, y = y))
    if(topo=="hexagonal" && ydim > 1 ) {
        pts[,1] <- pts[,1]+rep(c(0,0.5),each=xdim,length.out=nrow(pts))
    }
    if(topo=="rectangular") {
        diam <- sqrt(xdim^2+ydim^2)
    } else {
        diam <- sqrt(sum((pts[1,]-pts[nrow(pts),])^2))
    }
    res <- list(pts = pts, xdim = xdim, ydim = ydim, topo = topo,
                size = xdim*ydim, diam = diam)
    if(with.dist) {
        res$dist <- as.matrix(dist(pts,method="Euclidean"),diag=0)
    }
    class(res) <- "som_grid"
    res
}

summary.som_grid <- function(object,...) {
    print(object)
}

print.som_grid <- function(x,...) {
    cat("\nPrior structure for a Self-Organising Map\n\n")
    cat("Parameters:\n")
    cat("    topology:",x$topo,"\n")
    cat("       units:",x$size,"\n")
    cat(" x dimension:",x$xdim,"\n")
    cat(" y dimension:",x$ydim,"\n")
    cat("    diameter:",x$diam,"\n")
    cat("\n")
    invisible(x)
}

plot.som_grid <- function(x,col=NA,size=NA,add=FALSE,border=NULL,
                         colorValues=NA,sizeValues=NA,colormap=50,
                         withkey=FALSE,color.palette=heat.colors,...) {
    ## some additional error handling is needed
    args <- list(...)
    if(!add) {
        omar <- par()$mar
        on.exit(par(mar=omar))
        plane.mar <- c(0.5,0.5,4,0.5)
        if(is.null(args$main) | identical(args$main,"")) {
            plane.mar[3] <- 0.5
        }
        par(mar=plane.mar)
    }
    if(withkey & add) {
        stop("'withkey=TRUE' is incompatible with 'add=TRUE'")
    }
    ## take care of border
    if(length(border)>0) {
        border <- rep(border,x$size)
    }
    filter <- rep(TRUE,x$size)
    if(!identical(colorValues,NA)) {
        ## remove cells with NA value
        filter <- !is.na(colorValues)
        ## let's compute values to display
        limits <- range(colorValues,na.rm=TRUE)
        if(is.numeric(colormap)) {
            ## minimum two colors
            nbcolors <- max(2,as.integer(colormap))
            colormap <- color.palette(nbcolors)
        } else {
            nbcolors <- length(colormap)
        }
        breaks <- seq(from=limits[1],to=limits[2],length.out=nbcolors+1)
        code <- cut(colorValues,breaks=breaks,labels=FALSE,include.lowest=TRUE)
        col <- colormap[code]
        if(withkey) {
            def.par <- par(no.readonly = TRUE)
            on.exit(par(def.par))
            layout(matrix(c(2,1),nrow=1),widths=c(0.85,0.15))
            key.mar <- c(1,0.25,max(plane.mar[3],1),3)
            par(mar=key.mar)
            plot.new()
            plot.window(xlim=c(0,1),ylim=limits,yaxs="r")
            rect(0,breaks[-length(breaks)],1,breaks[-1],col=colormap)
            axis(4)
            plane.mar <- plane.mar
            plane.mar[4] <- 0.25
            par(mar=plane.mar)
        }
    } else {
        if(withkey) {
            warning("no key to generate")
        }
        ## take care of colors
        if(!identical(col,NA)) {
            col <- rep(col,length.out=x$size)
        }
    }
    if(!identical(sizeValues,NA)) {
        ## let's compute values to display
        limits <- range(sizeValues,na.rm=TRUE)
        if(limits[1]!=limits[2]) {
            size <- sqrt((sizeValues-limits[1])/(limits[2]-limits[1]))
            ## remove cells with NA value
            filter <- filter & !is.na(sizeValues)
        } else {
            size=NA
        }
    }
    
    if(x$topo=="rectangular") {
        if(identical(size,NA)) {
            basesize <- 0.5
        } else {
            basesize <- rep(0,x$size)
            basesize[!is.na(size)] <- size[!is.na(size)]/2
        }
        xleft <- (x$pts[,1]-basesize)[filter]
        xright <- (x$pts[,1]+basesize)[filter]
        ybottom <- (x$pts[,2]-basesize)[filter]
        ytop <- (x$pts[,2]+basesize)[filter]
        if(!add) {
            plot.args <- c(list(x=NA,xlim=range(xleft,xright),
                                ylim=range(ybottom,ytop),xlab="",
                                ylab="",axes=FALSE),args)
            if(!identical(args$type,"n")) {
                plot.args$type <- "n"
            }
            do.call("plot",plot.args)
        }
        if(!identical(args$type,"n")) {
            rect(xleft,ybottom,xright,ytop,col=col[filter],border=border[filter])
        }
    } else {
        if(identical(size,NA)) {
            edge <- 1/sqrt(3)
            dec <- 0.5
            hX <- rep(c(dec,   0,   -dec,  -dec,   0,    dec,NA),
                      times=x$size)
            hY <- rep(c(edge/2,edge,edge/2,-edge/2,-edge,-edge/2,NA),
                      times=x$size)
        } else {
            basesize <- rep(0,x$size)
            basesize[!is.na(size)] <- size[!is.na(size)]
            edge <- basesize/sqrt(3)
            dec <- basesize/2
            hX <- rep(dec,each=7)*rep(c(1,0,-1,-1,0,1,NA),times=x$size)
            hY <- rep(edge,each=7)*rep(c(1/2,1,1/2,-1/2,-1,-1/2,NA),times=x$size)
        }
        xpos <- (rep(x$pts[,1],each=7)+hX)[rep(filter,each=7)]
        ypos <- (rep(x$pts[,2],each=7)+hY)[rep(filter,each=7)]
        if(!add) {
            plot.args <- c(list(x=NA,xlim=range(xpos,na.rm=TRUE),
                                ylim=range(ypos,na.rm=TRUE),xlab="",
                                ylab="",axes=FALSE),args)
            if(!identical(args$type,"n")) {
                plot.args$type <- "n"
            }
            do.call("plot",plot.args)
        }
        if(!identical(args$type,"n")) {
            polygon(xpos,ypos,col=col[filter],border=border[filter])
        }
    }
}

identify.som_grid <- function(x, n=x$size,...) {
    sel <- rep(FALSE,x$size)
    res <- integer(0)
    while(sum(sel) < args$n) {
        pos <- locator(n=1,type="n")
        if(!length(pos)) break
        ## could be _way_ faster
        dpos <- dist(matrix(unlist(pos),ncol=2),x$pts)
        ans <- which.min(dpos)
        if(sel[ans]) {
            warning(paste("cell",ans,"is already selected"),immediate.=TRUE)
        } else {
            sel[ans] <- TRUE
            res <- c(res, ans)
            if(x$topo=="rectangular") {
                basesize <- 0.5
                rect(x$pts[ans,1]-basesize,x$pts[ans,2]-basesize,x$pts[ans,1]+basesize,x$pts[ans,2]+basesize,border="red",lwd=2)
            } else {
                edge <- 1/sqrt(3)
                dec <- 0.5
                hX <- c(dec,   0,   -dec,  -dec,   0,    dec,NA)
                hY <- c(edge/2,edge,edge/2,-edge/2,-edge,-edge/2,NA)
                xpos <- rep(x$pts[ans,1],each=7)+hX
                ypos <- rep(x$pts[ans,2],each=7)+hY
                polygon(xpos,ypos,border="red",lwd=2)
            }
        }
    }
    res
}
