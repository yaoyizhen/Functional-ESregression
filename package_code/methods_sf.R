



flr <- function(R,y,k)
{
    n <- length(y)
    Z <- (t(y) %*% R$xi[,1:k]) / n
    Z <- Z / R$L[1:k]
    Z
}

Lei2014 = function(grid,X,y,alpha=0.05,m0=NULL)
{
	b = function(k,kmax,alpha)
	{
		(qchisq(alpha/(kmax+1),df=k,lower.tail=F)-k)/sqrt(2*k)
	}

	n = nrow(X)
	PC = fpca(X)
	m = min(c(PC$maxk,dim(X)))
	kappa = PC$L
	phi = PC$U
	theta = flr(PC,y,m)

	# estimate sig2
	p = floor(sqrt(n))
	fitted = (X %*% phi[,1:p,drop=F] %*% theta[1:p,drop=F])/ncol(X)
	sig2 = mean((y-fitted)^2)

	if(is.null(m0))
	{
		m0 = floor(log(min(n,m)))
	}

	kmax = ceiling(log2(n^{1/3}/m0))
	Tn = sapply(0:kmax,function(k){
			mk = m0 * 2^k
			if(mk <= m)
			{
				Snk = sum(kappa[1:mk]*theta[1:mk]^2)*n/sig2
				Tnk = (Snk-mk) / sqrt(2*mk)
			}
			else -Inf
		})

	psi = any(Tn >= sapply(0:kmax,function(k) b(m0*2^k,kmax,alpha)))
	psi
}



Hilgert2013 = function(grid,X,y,alpha=0.05,k=NULL)
{
	n = nrow(X)
	PC = fpca(X)
	k = min(c(dim(X),floor(n/2)))
	lam = PC$L
	V = PC$U
	W = X %*% V / ncol(X)

	h = 2^(floor(log2(n))-1)
	Kn = 2^(0:h)
	Kn = Kn[Kn < min(dim(X))]
	tmp = sapply(Kn,function(k){
		svd.W = svd(W[,1:k])
		P = svd.W$u %*% t(svd.W$u)
		phik = sum((P %*% y)^2) * (n-k) / sum((y- P %*% y)^2)
		Tk1 = phik - k * qf(alpha/length(Kn),df1=k,df2=n-k,
							 lower.tail=F)
		#Tk2 = phik - k * qf(alpha/length(Kn),df1=k,df2=n-k)
	})

	Tn = max(tmp)
	Tn > 0
}


Lin2020 = function(X, Y, alpha=0.05, choose.k='dim', k=NULL, Ls.thresh=0.85, k.thresh=10, B=ceiling(50/alpha), tau=NULL, y.type='scalar', 
			tau.method="MGB", verbose=FALSE, cuda=FALSE, seq.only=FALSE, return.beta=FALSE, tpb=64, ncore=1, seed=1)
{
	if( y.type == 'scalar' ){
		n = nrow(X)    
		PCX = fpca(X)
    
		if( choose.k == 'dim' ){
			k.x = ifelse(is.null(k), min(dim(X)), k)
		}else if( choose.k == 'var' ){
			k.x = min(which(cumsum(PCX$L / sum(PC$L)) > Ls.thresh)[1], k.thresh)
		}

		W = as.matrix(PCX$xi[,1:k.x]) * mcfda::rep.col(Y,k.x)
	}else if( y.type == 'functional' ){
		n = nrow(X)
        
		PCX = fpca(X)
		PCY = fpca(Y)

		if( choose.k == 'dim' ){
			k.x = ifelse(is.null(k), min(dim(X)), k)
			k.y = ifelse(is.null(k), min(dim(X)), k)
		}else if( choose.k == 'var' ){
			k.x = min(which(cumsum(PCX$L / sum(PCX$L)) > Ls.thresh)[1], k.thresh)
			k.y = min(which(cumsum(PCY$L / sum(PCY$L)) > Ls.thresh)[1], k.thresh)
		}

		X_pcs = as.matrix(PCX$xi[,1:k.x])
		Y_pcs = as.matrix(PCY$xi[,1:k.y])
		W = t(sapply(1:n, function(i){c(outer(X_pcs[i,], Y_pcs[i,]))}))
	}else if( y.type == 'VC' ){
		n = nrow(Y)
    
		PCY = fpca(Y)

		if( choose.k == 'dim' ){
			k.y = ifelse(is.null(k), min(dim(X)), k)
		}else if( choose.k == 'var' ){
			k.y = min(which(cumsum(PCY$L / sum(PCY$L)) > Ls.thresh)[1], k.thresh)
		}
		Y_pcs = as.matrix(PCY$xi[,1:k.y])

		X = scale(X,center=TRUE,scale=FALSE)
		C = (t(X) %*% X) / (n)
		lambda = eigen(C)$value
		X_pcs = X %*% eigen(C)$vector

		if( k.y==1 ){
			W = as.matrix(sapply(1:n, function(i){c(outer(X_pcs[i,], Y_pcs[i,]))}))
		}else{
			W = t(sapply(1:n, function(i){c(outer(X_pcs[i,], Y_pcs[i,]))}))
		}
	
		if( return.beta ){
			W.bar = colMeans(W)
			psi = PCY$U[,1:k.y]
			beta = as.vector(psi %*% matrix(W.bar/lambda))
		}
	}

	if( seq.only ){
		return(W)
	}else{
		if( cuda ){
			results = hdtest(X=W, alpha=alpha, B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, tpb=tpb)
		}else{
			results = hdtest(X=W, alpha=alpha, side="==", B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, ncore=ncore, seed=seed)
			results.L = hdtest(X=W, alpha=alpha, side="<=", B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, ncore=ncore, seed=seed)
			results.R = hdtest(X=W, alpha=alpha, side=">=", B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, ncore=ncore, seed=seed)

		}
		if( return.beta ) results$beta = beta

		return.res = c(results$pvalue, results.L$pvalue, results.R$pvalue, results$selected.tau)
		return(return.res)
	}
}





