#' Sign propagation
totSignNAprop <- function(B){
    p <- nrow(B)
    
    sgn <- ifelse(is.na(B),0,sign(B)) ## Sign matrix
    msk <- ifelse(is.na(B), 0, 1) ## Sign is known
    pres  <- ifelse(is.na(B) | B!=0, 1, 0) ## first edge presence
    
    Psgn <- sgn
    Pmsk <- msk
    Ppres <- pres
    
    sumMat   <- matrix(0, p, p) ## Actual results
    knownMat <- matrix(0, p, p) ## known paths
    anyMat   <- matrix(0, p, p) ## any paths
    
    for(k in 1:(p-1)){
        fully <- (Pmsk==1) & (Ppres==1) ## fully annotated path at length K
        
        sumMat <- sumMat + Psgn*fully ## accumulate sign
        knownMat <- knownMat | fully ## mark existence
        anyMat <- anyMat | (Ppres == 1) ## mark path of any type
        
        Psgn <- Psgn %*% sgn
        Pmsk <- (Pmsk %*% msk  > 0) * 1
        Ppres <- (Ppres %*% pres  > 0) * 1
    }
    
    out <- matrix(0,p,p)
    out[knownMat] <- sign(sumMat[knownMat])
    out[!knownMat & anyMat]   <- NA ## Only NA
    out
}

#' @param gamma experimental parameter penalizing the longer paths
totalAverageNAprop_fast <- function(B,
  normalize_paths=TRUE, normalize_lengths=TRUE,
  gamma=1, K_max=NULL) {

  p <- nrow(B)
  stopifnot(ncol(B) == p)
  if (is.null(K_max)) K_max <- p - 1
  stopifnot(K_max >= 1, gamma > 0)

  B_val <- B
  B_val[is.na(B_val)] <- 0

  has_known <- (!is.na(B)) & (B != 0) ## Not NA, has value +-1
  has_any <- (B != 0 & !is.na(B)) | is.na(B) ## Non-zero, or NA

  K_known <- matrix(0, p, p)
  K_known[has_known] <- 1
  A_any <- matrix(0, p, p)
  A_any[has_any] <- 1
  
  ## Initialize
  P_sum <- B_val
  P_cnt <- matrix(0, p, p) ## How many paths?
  P_cnt[has_known] <- 1
  P_any <- has_any

  num <- matrix(0, p, p)
  den <- matrix(0, p, p)

  had_known_len <- matrix(FALSE, p, p)
  had_any_len   <- matrix(FALSE, p, p)

  for (k in seq_len(K_max)) {
    had_any_len <- had_any_len | P_any

    mask <- (P_cnt > 0)
    if (any(mask)) {
      val_k <- P_sum
      if (normalize_paths) {
        val_k[mask] <- P_sum[mask] / P_cnt[mask]
        val_k[!mask] <- 0
      } else {
        val_k[!mask] <- 0
      }
      w <- gamma^k
      num <- num + w * val_k ## Penalize the longer paths
      if (normalize_lengths) {
        den[mask] <- den[mask] + w
      }
      had_known_len <- had_known_len | mask
    }

    if (k == K_max) break

    ## Fast version
    P_sum <- P_sum %*% (B_val * K_known)
    P_cnt <- P_cnt %*% K_known
    P_any <- ( (P_any %*% A_any) > 0 )
  }

  out <- matrix(0, p, p)
  if (normalize_lengths) {
    nz <- (den > 0)
    out[nz] <- num[nz] / den[nz]
    out[!nz] <- 0
  } else {
    out <- num
  }

  only_na <- (!had_known_len) & had_any_len
  out[only_na] <- NA

  out
}

#' @export
sSID <- function(trueGraph, estGraph, trueSign=NULL, estSign=NULL,
    output = FALSE, spars = FALSE, lambda=0.5, weighted=FALSE) {
      ## Compute the base SID
      base <- structIntervDist(trueGraph, estGraph, output   = output)
      rawCorrectInt <- base$correctInt
      rawIncorrectInt <- base$incorrectMat
      
      
      signSID <- structIntervDist(trueGraph, estGraph,
                   trueSign = trueSign,
                   estSign  = estSign,
                   weighted = weighted,
                   output   = output)

      if (!weighted) {
	      RH <- signSID$incorrectMat - rawIncorrectInt
	      polPenalty <- sum(RH)
	      structPenalty <- sum(rawIncorrectInt)
      } else {
      	  mask <- (signSID$incorrectMat!=0)*1 - rawIncorrectInt
      	  mask[mask < 0] <- 0L ## Probably not needed
      	  polPenalty <- sum(signSID$incorrectMat * mask)
	      structPenalty <- sum(rawIncorrectInt)
      }

      ## ---- λ-weighted combined score ------------------------------------
      score <- (1-lambda)* structPenalty +
           (lambda) * polPenalty

    if(output){
      cat("sign-weighted SID:\n",
        "  structural =", structPenalty, "\n",
        "  polarity   =", polPenalty, "\n",
        "  λ          =", lambda, "\n",
        "  TOTAL      =", score, "\n")
    }

    list(score        = score,
         structural   = structPenalty,
         polarity     = polPenalty,
         lambda       = lambda)
}

structIntervDist <- function(trueGraph, estGraph, trueSign=NULL, estSign=NULL,
    output = FALSE, spars = FALSE, weighted=FALSE)
    # Copyright (c) 2013 - 2013  Jonas Peters  [peters@stat.math.ethz.ch]
    # All rights reserved.  See the file COPYING for license terms.
{
    # These are all initializations
    estGraph <- as(estGraph, "matrix") #to make the code better readable we sometimes write Gp instead of estGraph
    trueGraph <- as(trueGraph, "matrix") #to make the code better readable we sometimes write G instead of trueGraph
    p <- dim(trueGraph)[2]
    rownames(estGraph) <- 1:p
    colnames(estGraph) <- 1:p
    incorrectInt <- matrix(0,p,p)
    correctInt <- matrix(0,p,p)
    minimumTotal <- 0
    maximumTotal <- 0
    timePathMatrix2 <- 0
    timeAllComputePM2 <- 0
    timeAllComputePM <- 0
    timeAlldSep <- 0
    timeExpGraph <- 0
    numChecks <- 0
    Gtmp <- diag(1,p)
    ptmtotal <- proc.time()

    # Compute the path matrix whose entry (i,j) is TRUE if there is a directed path
    # from i to j. The diagonal is TRUE, too.
    PathMatrix <- computePathMatrix(trueGraph, spars)
    PathMatrix <- as(PathMatrix, "matrix")

    # We now compute the undirected graph and all its connected components.
    # The graph does not contain undirected components if it is a DAG.
    Gp.undir <- estGraph * t(estGraph)
    gp.undir <- as(Gp.undir,"graphNEL")
    conn.comp <- connectedComp(gp.undir)
    numConnComp <- length(conn.comp) # == p if (but not only if) estGraph is a DAG
    GpIsEssentialGraph <- TRUE
    for (ll in 1:numConnComp)
    {
        conn.comp[[ll]] <- as.numeric(conn.comp[[ll]])
        if(length(conn.comp[[ll]]) > 1)
        {
            chordal <- igraph::is.chordal(igraph::igraph.from.graphNEL(as(Gp.undir[conn.comp[[ll]],conn.comp[[ll]]],"graphNEL")),fillin=TRUE)$chordal
            if(!chordal)
            {
                show("The estimated graph is not chordal, i.e. it is not a CPDAG! We thus consider local expansions of the graph (some combinations of which may lead to cycles).")
                GpIsEssentialGraph <- FALSE
            }
            if(length(conn.comp[[ll]]) > 8)
            {
                show("The connected component is too large (>8 nodes) in order to be extended to all DAGs in a reasonable amount of time. We thus consider local expansions of the graph (some combinations of which may lead to cycles).")
                GpIsEssentialGraph <- FALSE
            }
        }
    }

    for (ll in 1:numConnComp)
    {
        ptm <- proc.time()
        if(length(conn.comp[[ll]]) > 0)
        {
            if(GpIsEssentialGraph)
            {
                # expand the connected component into DAGs
                if(length(conn.comp[[ll]]) > 1)
                {
                    mmm <- allDagsJonas(estGraph,conn.comp[[ll]])
                } else
                {
                    mmm <- matrix(estGraph,1,p^2)
                }
                if(sum(mmm == -1) == 1)
                {
                    GpIsEssentialGraph <- FALSE
                    mmm <- matrix(estGraph,1,p^2)
                }

                # each row in mmm contains one DAG.
                # the first p entries of estGraph are the parents of node 1
                # in the following lines we change this to: the first p entries of estGraph are the children of node 1
                newInd <- seq(1,p^3,by=p) - rep(seq(0,(p-1)*(p^2-1),by=(p^2-1)),each = p)
                # newer and faster (but not checked yet):
                # newInd <- p*seq(0,p^2-1)+rep(1,p^2) - rep(p^2*seq(0,p-1)-seq(0,p-1), each = p)
                dimM <- dim(mmm)
                mmm <- matrix(mmm[,newInd],dimM)

                if(is.null(mmm))
                {
                    show("Something is wrong. Maybe the estimated graph is not a CPDAG? We expand the undirected components locally.")
                    GpIsEssentialGraph <- FALSE
                } else
                {
                    incorrectSum <- rep(0,dim(mmm)[1])
                }
            }
        }
        timeExpGraph <- timeExpGraph + proc.time() - ptm

        for(i in conn.comp[[ll]]) # this for loop is over nodes in the conn. comp.
        {
            paG <- which(trueGraph[,i]==1) #parents of i in trueGraph
            certainpaGp <- which((estGraph[,i]*(rep(1,p)-estGraph[i,])) == 1) # these nodes are parents of i in estGraph
            possiblepaGp <- which((estGraph[,i]*estGraph[i,]) == 1) # all nodes j s.t. (i,j) == (j,i) == 1 in estGraph
            if(!GpIsEssentialGraph) #in this case go through all local combinations of parents. We do not care whether this is consistent with a graph structure.
            {
                maxcount <- 2^length(possiblepaGp) #nr of possible parent sets
                uniqueRows <- 1:maxcount
                mmm <- t(matrix(rep(t(estGraph)[1:length(estGraph)],maxcount),length(estGraph),maxcount)) #write them into mm (each row is a matrix)
                mmm[,i+(possiblepaGp-1)*p] <- as.matrix(expand.grid( rep( list(0:1), length(possiblepaGp) ) )) #cont.
                incorrectSum <- rep(0,maxcount) #for each i this will become the nr of j s.t. the intervention (i,j) is incorrect
            } else
            {
                if(dim(mmm)[1]>1)
                {
                    # each row in mmm contains a different DAG expansion of the l-th conn.comp. However, the parent sets of node i might be the same for many DAGs.
                    # construct uniqueRows that indicate the rows with different sets of parents for node i.
                    allParentsOfI <- seq(i,(p-1)*p+i,by=p)
                    uniqueRows <- which(!duplicated(mmm[,allParentsOfI])) #of mmm
                    maxcount <- length(uniqueRows) #maxcount is the number of different parent sets for node i in the ll-th conn. comp.
                } else #this means we have a DAG
                {
                    maxcount <- 1
                    uniqueRows <- 1
                }
            }

            if(!is.null(trueSign) && !is.null(estSign)){
                # p <- nrow(trueSign)

                Btrue  <- sign(trueSign)#matrix(0L,p,p)
#                Btrue[!is.na(trueSign)] <- sign(trueSign[!is.na(trueSign)])
                Best   <- sign(estSign)
                
                if (weighted) {
	                signACE.true <- totalAverageNAprop_fast(Btrue)
	                signACE.est  <- totalAverageNAprop_fast(Best)                	
                } else {
	                signACE.true <- totSignNAprop(Btrue)
	                signACE.est  <- totSignNAprop(Best)                	
                }
            } else {
            	# --- normal SID
                signACE.true <- signACE.est <- NULL
            }

            count <- 1
            while(count <= maxcount) # go through all expansions. In case of a CPDAG, we only go through uniqueRows which indicate the unique set of parents of i.
            {
                if(maxcount == 1) #maxcount is the number of (local) expansions we consider. if it is 1, we have only one set of possible parents
                {
                    paGp <- certainpaGp
                } else
                {
                    Gpnew <- t(matrix(mmm[uniqueRows[count],],p,p))
                    paGp <- which(Gpnew[,i] == 1) # the set of parents we have to check
                    if(output)
                    {
                        cat(i," has ", length(paGp), " parents in expansion nr. ", uniqueRows[count], " of Gp:")
                        show(paGp)
                    }
                }

                #the following computations are the same for all j (i is fixed)
                ptm <- proc.time()
                PathMatrix2 <- computePathMatrix2(trueGraph,paGp,PathMatrix,spars)
                timePathMatrix2 <- timePathMatrix2 + proc.time() - ptm

                ptm <- proc.time()
                checkAlldSep <- dSepAdji(trueGraph,i,paGp,PathMatrix,PathMatrix2,spars=spars)
                numChecks <- numChecks + 1
                timeAlldSep <- timeAlldSep + proc.time() - ptm
                timeAllComputePM2 <- timeAllComputePM2 + checkAlldSep$timeComputePM2
                timeAllComputePM <- timeAllComputePM + checkAlldSep$timeComputePM
                reachableWOutCausalPath <- checkAlldSep$reachableOnNonCausalPath


                for(j in 1:p)
                {
                    if(i != j) # test the intervention effect from i to j
                    {
                        # cat(i, j ,"\n")
                        # The order of the following checks and the flag finished are
                        # made such that as few tests are performed as possible.

                        finished <- FALSE
                        ijGNull <- FALSE
                        ijGpNull <- FALSE

                        # ijGNull means that the causal effect from i to j is zero in G
                        # more precisely, p(x_j | do (x_i=a)) = p(x_j)
                        if(PathMatrix[i, j] == 0)
                        {
                            ijGNull <- TRUE
                        }

                        # if j->i exists in Gp
                        if( (sum(paGp==j)==1) )
                        {
                            ijGpNull <- TRUE
                        }

                        # if both are zero
                        if(ijGpNull & ijGNull)
                        {
                            finished <- TRUE
                            correctInt[i,j] <- 1
                            # We do not want sign calculation here as
                            # both effect are zero
                        }

                        # if Gp predicts zero but G says it is not
                        if(ijGpNull & !ijGNull)
                        {
                            incorrectInt[i,j] <- 1
                            incorrectSum[uniqueRows[count]] <- incorrectSum[uniqueRows[count]] + 1
                            ###############
                            # also add one to all entries of incorrectSum that have the same set of parents of i - find them
                            allOthers <- setdiff(1:(dim(mmm)[1]), uniqueRows)
                            if(length(allOthers)>1)
                            {
                                indInAllOthers <- which(colSums(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                if(length(indInAllOthers)>0)
                                {
                                    incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                }
                            }
                            if(length(allOthers) == 1)
                            {
                                indInAllOthers <- which(sum(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                if(length(indInAllOthers)>0)
                                {
                                    incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                }
                            }
                            #############
                            finished <- TRUE
                        }

                        # if the set of parents are the same
                        if(!finished && setequal(paG,paGp))
                        {   
                            if (output) {
                                cat("# if the set of parents are the same\n")
                                cat("paG: ", paG, "\n")
                                cat("paGp: ", paGp, "\n")                                
                            }
                            finished <- TRUE
                            correctInt[i,j] <- 1


                            if(!is.null(signACE.true)){
                                ## If NA, we skip the path
                            	if (!is.na(signACE.true[i,j])) {
                                        if (weighted) {
                                        	# Weighted: absolute difference in net effect
                                        	ne <- abs(signACE.est[i,j] - signACE.true[i,j])
                                            correctInt[i,j]  <- 0
                                            incorrectInt[i,j] <- ne
                                            incorrectSum[uniqueRows[count]] <-
                                               incorrectSum[uniqueRows[count]] + ne
                                        } else {
                                        	# Binary: just count the incorrect path
                                        	## Initially we look only for the path with non-zero effect
                                            if(signACE.true[i,j] != 0L){
    	                                        if(signACE.est[i,j] != signACE.true[i,j]){
    	                                                correctInt[i,j]  <- 0
    	                                                incorrectInt[i,j] <- 1
    	                                                incorrectSum[uniqueRows[count]] <-
    	                                                   incorrectSum[uniqueRows[count]] + 1                                            	
    	                                        }
                                          }

                                    }                                    		
                            	}

                            }
                        }

                        # this part contains the difficult computations
                        if( !finished )
                        {
                            if(PathMatrix[i, j] > 0)
                            {
                                #which children are part of a causal path?
                                chiCausPath <- which( trueGraph[i,] & PathMatrix[,j])
                                #check whether in paGp there is a descendant of a "proper" child of i
                                if(sum(PathMatrix[chiCausPath,paGp])>0)
                                {
                                    incorrectInt[i,j] <- 1
                                    incorrectSum[uniqueRows[count]] <- incorrectSum[uniqueRows[count]] + 1
                                    ###############
                                    # also add one to all entries of incorrectSum that have the same set of parents of i - find them
                                    allOthers <- setdiff(1:(dim(mmm)[1]), uniqueRows)
                                    if(length(allOthers)>1)
                                    {
                                        indInAllOthers <- which(colSums(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                        if(length(indInAllOthers)>0)
                                        {
                                            incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                        }
                                    }
                                    if(length(allOthers) == 1)
                                    {
                                        indInAllOthers <- which(sum(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                        if(length(indInAllOthers)>0)
                                        {
                                            incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                        }
                                    }
                                    #############
                                    finished <- TRUE
                                }
                            }

                            if(!finished)
                            {
                                #check whether all non-causal paths are blocked
                                if(reachableWOutCausalPath[j]==1)
                                {
                                    incorrectInt[i,j] <-  1
                                    incorrectSum[uniqueRows[count]] <- incorrectSum[uniqueRows[count]] + 1
                                    ###############
                                    # also add one to all entries of incorrectSum that have the same set of parents of i - find them
                                    allOthers <- setdiff(1:(dim(mmm)[1]), uniqueRows)
                                    if(length(allOthers)>1)
                                    {
                                        indInAllOthers <- which(colSums(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                        if(length(indInAllOthers)>0)
                                        {
                                            incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                        }
                                    }
                                    if(length(allOthers) == 1)
                                    {
                                        indInAllOthers <- which(sum(!xor(mmm[uniqueRows[count],allParentsOfI],t(mmm[allOthers,allParentsOfI])))==p)
                                        if(length(indInAllOthers)>0)
                                        {
                                            incorrectSum[allOthers[indInAllOthers]] <- incorrectSum[allOthers[indInAllOthers]] + rep(1,length(indInAllOthers))
                                        }
                                    }
                                    #############

                                } else
                                {
                                    correctInt[i,j] <- 1
                                    
                                    if(!is.null(signACE.true)){
                                        ## If NA, we skip the path
                                        if (!is.na(signACE.true[i,j])) {
                                                if (weighted) {
                                                    # Weighted: absolute difference in net effect
                                                    ne <- abs(signACE.est[i,j] - signACE.true[i,j])
                                                    correctInt[i,j]  <- 0
                                                    incorrectInt[i,j] <- ne
                                                    incorrectSum[uniqueRows[count]] <-
                                                       incorrectSum[uniqueRows[count]] + ne
                                                } else {
                                                    # Binary: just count the incorrect path
                                                    if(signACE.true[i,j] != 0L){
                                                        if(signACE.est[i,j] != signACE.true[i,j]){
                                                                correctInt[i,j]  <- 0
                                                                incorrectInt[i,j] <- 1
                                                                incorrectSum[uniqueRows[count]] <-
                                                                   incorrectSum[uniqueRows[count]] + 1                                              
                                                    }
                                                }

                                            }                                           
                                        }

                                    }
                                }
                            }
                        }
                    }
                } #for-loop over j
                count <- count + 1
            } # while-loop count<=maxcount
            if(!GpIsEssentialGraph)
            {
                minimumTotal <- minimumTotal + min(incorrectSum)
                maximumTotal <- maximumTotal + max(incorrectSum)
                incorrectSum <- 0
            }
            if(length(incorrectSum)>1 & output)
            {
                cat("For variable ", i, "we have more than one possible set of parents.\n")
                cat("The following vector is adding the number of incorrect interventions for the possible parent sets.\n")
                cat("(the computation is done in a clever way since some of the components may correspond to the same parent set of node ",i,").\n")
                show(incorrectSum)
                cat("Only for a new connected component this vector is set to zero again.\n\n")
            }
        } # i in conn.comp
        minimumTotal <- minimumTotal + min(incorrectSum)
        maximumTotal <- maximumTotal + max(incorrectSum)
        incorrectSum <- 0
    }
    timeTotal <- proc.time()-ptmtotal

    # The rest is output and return.
    if(output && p < 11)
    {
        show("These all are incorrectly predicted interventions:")
        show(incorrectInt)
        show("And these are all correctly predicted interventions:")
        show(correctInt)
    }

    ress <- list()
    # --- if sign is provided, signed version will be returned.
    # --- if weighted, sum of weights is returned
    ress$sid <- sum(incorrectInt)
    # ---
    ress$sidUpperBound <- maximumTotal
    ress$sidLowerBound <- minimumTotal
    ress$incorrectMat <- incorrectInt
    ress$correctInt <- correctInt
    if(output)
    {
        cat("Time needed for ... \n")
        cat("... expanding the graph: ",timeExpGraph[3] ,"\n")
        cat("... computing path matrices (used for checking d-seps): ",timePathMatrix2[3] ,"\n")
        cat("... checking d-separations: ",timeAlldSep[3] ,"\n")
        cat("... ... herof: computePathMatrix2: ",timeAllComputePM2 ,"\n")
        cat("... ... herof: computePathMatrix: ",timeAllComputePM ,"\n")
        cat("... in total: ",timeTotal[3] ,"\n")
        cat("number of times we ran *check all d-seps*:", numChecks,"\n")
    }
    return(ress)
}
