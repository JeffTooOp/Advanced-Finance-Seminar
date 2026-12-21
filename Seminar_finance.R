# Pricing Multi-Asset Options | Tensor Trains versus Monte Carlo
# Open this file in RStudio and click Source, or run Rscript Seminar_finance.R.
# No data files required. Model inputs are synthetic. Tested with R 4.5.
# One output folder per run in the current working directory.
# Full replication can take hours. The largest TT cases need several GB.
# Optional: set quick to TRUE for a small demonstration only.
(function(){
# Choose settings here only. No path configuration is necessary.
quick <- FALSE
# Optional: change "all" to "repricing" to run only the repeated-valuation study,
# or to "core" for the seven original tables and checks.
section <- "all"
stopifnot(section %in% c("all","core","repricing"))
cores <- parallel::detectCores(logical=FALSE)
workers <- if(is.na(cores)) 2L else max(1L,min(6L,cores-1L))
N <- if (quick) 20000 else 1e6
dims <- if (quick) c(2,5) else c(2,5,10,15)
nref <- if (quick) 100000 else 1e9
nval <- if (quick) 50000 else 4e7
RNGkind("Mersenne-Twister","Inversion","Rejection")
if (!requireNamespace("mvtnorm",quietly=TRUE)) {
  if (file.access(.libPaths()[1],2)!=0) {
    lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"),.Platform$path.sep,fixed=TRUE)[[1]][1])
    dir.create(lib,recursive=TRUE,showWarnings=FALSE)
    .libPaths(c(lib,.libPaths()))
  }
  install.packages("mvtnorm",repos="https://cloud.r-project.org")
  if (!requireNamespace("mvtnorm",quietly=TRUE)) stop("Install mvtnorm and rerun. Internet is required for installation.")
}
dest <- tempfile(if(quick) "Demo_" else "Seminar_",tmpdir=getwd())
if(!dir.create(dest)) stop("Choose a writable working directory.")
message("Results: ",dest)
report <- function(...) {
  line <- paste(format(Sys.time(),"%H:%M:%S"),paste0(...,collapse=""))
  message(line)
  cat(line,"\n",file=file.path(dest,"run.txt"),append=TRUE)
}
report(if(quick) "DEMO ONLY" else "Full run", " | R ",as.character(getRversion()),
       " | mvtnorm ",as.character(packageVersion("mvtnorm")))
report("Paths: plain ",N,", controls ",4*N,", basket references ",nref,", validation ",nval)
report("Section: ",section," | OS: ",Sys.info()[["sysname"]]," | architecture: ",R.version$arch)
report("Detected physical cores: ",cores," | requested PSOCK workers: ",workers)
report("Thread variables (empty means unspecified): ",
       paste(names(Sys.getenv(c("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"))),
             Sys.getenv(c("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")),sep="=",collapse=", "))
report("BLAS: ",basename(unname(extSoftVersion()["BLAS"])))
report("Sampled two-site SVD above 15 million entries. Time limit per dependence case: 1800 s.")
report("Controls: 0 none, 1 geometric put, 2 geometric and average calls, 3 also two-asset call.")
report("Times in seconds. Greek values are unscaled. nobs=0 denotes population inputs.")
save_rows <- function(name,x) {
  path <- file.path(dest,paste0(name,".csv"))
  more <- file.exists(path)
  write.table(x,path,sep=",",row.names=FALSE,col.names=!more,append=more)
}
# 1. Numerical routines. All contracts use r=3%, sigma=20%, T=1, K=S0=100.
# Cores have dimensions (left rank, grid, right rank). R stores columns first.
rk <- function(s,eps) max(1L,sum(rev(cumsum(rev(s^2)))>eps^2*sum(s^2)))
ranks <- function(G) sapply(G[-length(G)],function(a) dim(a)[3])
left <- function(a) matrix(a,ncol=dim(a)[3])
right <- function(a) matrix(a,nrow=dim(a)[1])
contract <- function(A,B) {
  z <- matrix(1)
  for(k in seq_along(A)) {
    m <- t(z)%*%right(A[[k]])
    z <- t(matrix(m,ncol=dim(A[[k]])[3]))%*%left(B[[k]])
  }
  z[1,1]
}
evaluate <- function(G,idx) {
  v <- matrix(1,nrow(idx),1)
  for(k in seq_along(G)){
    a <- G[[k]]; out <- matrix(0,nrow(idx),dim(a)[3])
    for(j in seq_len(ncol(v))) out <- out+v[,j]*matrix(a[j,idx[,k],],nrow(idx))
    v <- out
  }
  v[,1]
}
# Real Gaussian train: right orthogonalisation, then left SVD truncation
round_tt <- function(G,eps) {
  for(k in length(G):2) {
    q <- qr(t(right(G[[k]])),tol=0)
    a <- dim(G[[k]]); b <- dim(G[[k-1]])
    G[[k]] <- array(t(qr.Q(q)),c(nrow(qr.R(q)),a[2:3]))
    G[[k-1]] <- array(left(G[[k-1]])%*%t(qr.R(q)),c(b[1:2],nrow(qr.R(q))))
  }
  for(k in seq_len(length(G)-1)){
    a <- dim(G[[k]]); b <- dim(G[[k+1]])
    s <- svd(left(G[[k]])); j <- seq_len(rk(s$d,eps))
    G[[k]] <- array(s$u[,j],c(a[1:2],length(j)))
    G[[k+1]] <- array((s$d[j]*t(s$v[,j,drop=FALSE]))%*%right(G[[k+1]]),c(length(j),b[2:3]))
  }
  G
}
maxvol <- function(a) {
  j <- qr(t(a),LAPACK=TRUE)$pivot[seq_len(ncol(a))]
  b <- a%*%solve(a[j,,drop=FALSE])
  for(step in 1:200) {
    i <- arrayInd(which.max(abs(b)),dim(b))
    if(abs(b[i])<=1.05) break
    j[i[2]] <- i[1]
    row <- b[i[1],]; row[i[2]] <- row[i[2]]-1
    b <- b-tcrossprod(b[,i[2]],row/b[i])
  }
  list(idx=j,b=b)
}
thin <- function(x,eps,cap) {
  # Randomised range finder with 16 extra columns and one power step.
  l <- 32L
  repeat {
    if(min(dim(x))<=400 || 2*l>=min(dim(x))){ s <- svd(x); break }
    q <- qr.Q(qr(x%*%matrix(rnorm(ncol(x)*l),ncol(x)),tol=0))
    q <- qr.Q(qr(x%*%crossprod(x,q),tol=0))
    s <- svd(crossprod(q,x))
    if(rk(s$d,eps)<=l-16){ s$u <- q%*%s$u; break }
    l <- l*2
  }
  j <- seq_len(min(cap,rk(s$d,eps)))
  list(u=s$u[,j,drop=FALSE],v=s$v[,j,drop=FALSE],d=s$d[j])
}
# Large two-site SVD: learn column space on sampled columns, interpolate
# from pivot rows, and check the interpolation on independent columns.
# No full (n*r) x (n*r) array is materialised here.
cross_svd <- function(x,y,l,r,eps,cap) {
  nr <- nrow(x); nc <- nrow(y)
  cols <- function(j) exp(-tcrossprod(x,y[j,,drop=FALSE])-outer(l,r[j],"+")/2)
  test <- sample.int(nc,64); hold <- cols(test)
  pool <- setdiff(seq_len(nc),test)
  for(width in c(384,768,1536)){
    if(width>768) message("  Cross approximation: ",nr," x ",nc,", sample ",width)
    B <- cols(sample(pool,min(length(pool),width)))
    # Orthogonal basis and a well conditioned interpolation submatrix
    a <- svd(B,nv=0)
    k <- min(rk(a$d,eps/100),cap+80)
    U <- a$u[,seq_len(k),drop=FALSE]
    j <- qr(t(U),LAPACK=TRUE)$pivot[seq_len(k)]
    rows <- exp(-tcrossprod(x[j,,drop=FALSE],y)-outer(l[j],r,"+")/2)
    D <- solve(U[j,,drop=FALSE],rows)
    err <- norm(U%*%D[,test,drop=FALSE]-hold,"F")/norm(hold,"F")
    if(err < eps || width>=length(pool)) break
  }
  if(!is.finite(err)||err>10*eps) stop("Sampled SVD failed accuracy check")
  s <- svd(D)
  j <- seq_len(min(cap,rk(s$d,eps)))
  list(u=U%*%s$u[,j,drop=FALSE],v=s$v[,j,drop=FALSE],d=s$d[j])
}
gaussian <- function(S,u,eps=1e-9,cap=400,seed=1) {
  set.seed(seed); d <- nrow(S); n <- length(u)
  I <- J <- vector("list",d+1); G <- vector("list",d)
  I[[1]] <- J[[d+1]] <- matrix(integer(),1,0)
  init <- matrix(sample.int(n,4*d,TRUE),4)
  for(k in 2:d) J[[k]] <- unique(init[,k:d,drop=FALSE])
  test <- matrix(sample.int(n,2000*d,TRUE),2000)
  x <- matrix(u[test],2000); exact <- exp(-rowSums((x%*%S)*x)/2)
  prev <- NULL
  for(iter in 1:10){
    if(d>=6 && eps==1e-8 && iter>1) message("  Sweep ",iter," of at most 10")
    for(forward in c(TRUE,FALSE)) for(k in if(forward) 1:(d-1) else (d-1):1) {
      a <- I[[k]]; b <- J[[k+2]]; p <- nrow(a); q <- nrow(b)

      X <- cbind(a[rep(seq_len(p),n),,drop=FALSE],rep(seq_len(n),each=p))
      Y <- cbind(rep(seq_len(n),q),b[rep(seq_len(q),each=n),,drop=FALSE])
      x <- matrix(u[X],n*p); y <- matrix(u[Y],n*q)
      L <- 1:k; R <- (k+1):d
      l <- rowSums((x%*%S[L,L,drop=FALSE])*x)
      r <- rowSums((y%*%S[R,R,drop=FALSE])*y)
      # Sample large two-site matrices to avoid forming all entries.
      xy <- x%*%S[L,R,drop=FALSE]
      if(nrow(x)*nrow(y)>1.5e7){
        s <- cross_svd(xy,y,l,r,eps,cap)
      } else {
        M <- exp(-tcrossprod(xy,y)-outer(l,r,"+")/2)
        s <- thin(M,eps,cap); rm(M)
      }
      h <- length(s$d)
      if(forward) {
        z <- maxvol(s$u); I[[k+1]] <- X[z$idx,,drop=FALSE]
      } else {
        z <- maxvol(s$v); J[[k+1]] <- Y[z$idx,,drop=FALSE]
        G[[k+1]] <- array(t(z$b),c(h,n,q))
        if(k==1) G[[1]] <- array(s$u%*%(s$d*t(s$v[z$idx,,drop=FALSE])),c(1,n,h))
      }
    }
    err <- sqrt(mean((evaluate(G,test)-exact)^2)/contract(G,G)*n^d)
    if(iter>=2 && (err<eps || (err<10*eps && max(abs(ranks(G)-prev))<=1))) break
    prev <- ranks(G)
  }
  attr(G,"diagnostic") <- c(sweeps=iter,error=err)
  G
}
# Parameters follow the seminar. All prices are in currency units.
common <- function(d,rho=.5) rho+(1-rho)*diag(d)
ar1 <- function(d,rho=.8) rho^abs(outer(1:d,1:d,"-"))
sectors <- function(d,mixed=FALSE) {
  id <- rep(1:2,each=d/2)
  if(mixed) id <- rep(1:2,d/2)
  .2+.475*outer(id,id,"==")+.325*diag(d)
}
grid_n <- function(C,h=.6) max(96,8*ceiling(11*sqrt(max(diag(solve(.04*C)))/2)/(8*h)))
# Shift to the right half-plane before the Stirling expansion.
logGamma <- function(z){
  shift <- 0
  for(i in 1:12){shift <- shift+log(z); z <- z+1}
  (z-.5)*log(z)-z+log(2*pi)/2-shift+1/(12*z)-1/(360*z^3)+1/(1260*z^5)-
    1/(1680*z^7)+1/(1188*z^9)-691/(360360*z^11)
}
weights <- function(f) {
  # Direct convolution preserves very small positive tail weights.
  a <- list(1)
  for(j in seq_along(f)){
    b <- a[[j]]; v <- Mod(f[[j]])^2; x <- numeric(length(b)+length(v)-1)
    for(i in seq_along(v)){ix <- seq_along(b)+i-1; x[ix] <- x[ix]+v[i]*b}
    a[[j+1]] <- x
  }
  lapply(a,sqrt)
}
paytrain <- function(f,H,eps) {
  d <- length(f); n <- length(f[[1]])
  l <- weights(f); r <- weights(rev(f)); U <- matrix(1); G <- list()
  for(k in 1:d){
    A <- Conj(t(U*l[[k]])); m <- ncol(A)
    if(k<d){
      x <- l[[k+1]]; y <- r[[d-k+1]]
      M <- outer(x,y)*H[outer(seq_along(x)-1,seq_along(y),"+")]
      s <- svd(M,nv=0); U <- s$u[,seq_len(rk(s$d,eps)),drop=FALSE]
      D <- U/ifelse(x>0,x,Inf)
    } else D <- matrix(H)
    g <- array(0i,c(nrow(A),n,ncol(D)))
    for(i in 1:n) g[,i,] <- f[[k]][i]*(A%*%D[i-1+seq_len(m),,drop=FALSE])
    G[[k]] <- g
  }
  G
}
clock <- function() unname(proc.time()[3])
price <- function(C,put=FALSE,n=96,h=.6,damp=1.5,eps=1e-8,cross=eps/10,
                  full=FALSE,spot=rep(100,nrow(C)),K=100,cache=FALSE) {
  d <- nrow(C); S <- .04*C; u <- h*((1:n)-(n+1)/2)
  R <- rep(if(put) -damp else damp,d)
  stopifnot(damp>0,put||sum(R)>1,all(spot>0),K>0)
  a <- log(spot/K)-if(put) log(d) else 0
  b <- drop(.01+S%*%R+a)
  front <- K*exp(-.03+sum(R*(.01+a+.5*S%*%R)))*(h/(2*pi))^d
  z <- -R[1]-1i*u; sums <- h*(0:(d*(n-1))-d*(n-1)/2)
  g <- if(put) exp(logGamma(z)) else 1/z
  H <- if(put) exp(-logGamma(2-sum(R)-1i*sums)) else (-1)^(d+1)/(1-sum(R)-1i*sums)
  f <- lapply(b,function(x) g*exp(1i*u*x))
  if(full || d==1){
    stopifnot(n^d<3e6)
    I <- as.matrix(expand.grid(rep(list(1:n),d))); x <- matrix(u[I],ncol=d)
    v <- exp(-rowSums((x%*%S)*x)/2)*H[1+rowSums(I-1)]
    for(j in 1:d) v <- v*f[[j]][I[,j]]
    return(Re(front*sum(v)))
  }
  start <- clock(); raw <- gaussian(S,u,cross)
  A <- round_tt(raw,eps); t1 <- clock()
  B <- paytrain(f,H,eps); t2 <- clock()
  if(cache){
  # Contract all cores except the first one from right to left.
  Z <- matrix(1)
  for(k in d:2) {
    a1 <- dim(A[[k]])[1]
    W <- matrix(left(A[[k]])%*%Z,nrow=a1)
    Z <- W%*%t(right(B[[k]]))
  }
  coeff <- front*rowSums((left(A[[1]])%*%Z)*left(B[[1]]))
  # Changing S1 multiplies the integrand by (s/100)^(R1+iu).
  return(function(s) {
    E <- exp(outer(log(s/100),-z))
    cbind(price=drop(Re(E%*%coeff)),delta=drop(Re(E%*%(-z*coeff)))/s)
  })
  }
  p <- Re(front*contract(A,B)); t3 <- clock()
  derivative <- function(w){
    D <- B; D[[1]] <- B[[1]]*w
    Re(front*contract(A,D))
  }
  data.frame(d,put,n,h,damp,eps,cross,price=p,delta=derivative(-z/spot[1]),
    gamma=derivative(z*(z+1)/spot[1]^2),rank=max(ranks(A)),rankP=max(ranks(B)),
    profile=paste(ranks(A),collapse="-"),seconds=t3-start,tPhi=t1-start,tP=t2-t1,
    tSum=t3-t2,diagnostic=unname(attr(raw,"diagnostic")[2]))
}
# Quadrature for price and first-asset Greeks at S=K=100.
reference <- function(d,rho=.5,n=150){
  stopifnot(rho>=0,rho<1)
  rule <- function(b){
    J <- matrix(0,length(b)+1,length(b)+1)
    J[cbind(seq_along(b),seq_along(b)+1)] <- b
    e <- eigen(J+t(J),symmetric=TRUE)
    list(x=e$values,w=e$vectors[1,]^2)
  }
  z <- rule(sqrt(seq_len(n-1))); i <- seq_len(2*n-1)
  t <- rule(i/sqrt(4*i^2-1)); b <- .2*sqrt(1-rho)
  x <- outer(.01+.2*sqrt(rho)*z$x,t$x+1,"-")/b
  v <- outer(z$w,2*t$w*100*exp(t$x+1-.03))*pnorm(x)^(d-1)
  c(price=sum(v*pnorm(x)),delta=sum(v*dnorm(x))/(100*b),
    gamma=-sum(v*dnorm(x)*(1+x/b))/(10000*b))
}
johnson <- function(C,points=4e6*nrow(C)){
  if(!requireNamespace("mvtnorm",quietly=TRUE)) stop("Install mvtnorm first")
  d <- nrow(C); S <- .04*C; E <- diag(d)
  prob <- function(a,B) as.numeric(mvtnorm::pmvnorm(upper=drop(a),sigma=B,
    algorithm=mvtnorm::GenzBretz(maxpts=points,abseps=1e-9,releps=1e-8)))
  total <- 0
  for(i in 1:d){
    A <- rbind(E[i,],sweep(E[-i,,drop=FALSE],2,E[i,],"-"))
    total <- total+100*prob(A%*%(.01+S[,i]),A%*%S%*%t(A))
  }
  total-100*exp(-.03)*prob(rep(.01,d),S)
}
geometric <- function(C,put=TRUE){
  v <- .04*mean(C); a <- .01/sqrt(v); b <- a+sqrt(v)
  s <- if(put) -1 else 1
  100*exp(-.03)*s*(exp(.01+v/2)*pnorm(s*b)-pnorm(s*a))
}
mc <- function(C,N=1e6,put=FALSE,controls=0,seed=42,greeks=FALSE,batch=25000,
               target="option"){
  # controls: 0 plain, 1 geometric, 2 add average call, 3 add two-asset call
  d <- nrow(C); stopifnot(N%%2==0,N>=4,controls%in%0:3,!put||controls<=1,
    !greeks||(!put&&controls==0),controls<3||d>2)
  set.seed(seed); S <- .04*C; L <- chol(S); score <- solve(S)[,1]
  known <- c(geometric(C,put),geometric(diag(1),FALSE))
  if(controls==3) known <- c(known,reference(2,C[1,2])[1])
  eval_pay <- function(x) {
    P <- 100*exp(x+.01); avg <- rowMeans(P)
    low <- P[,1]
    if(d>1) for(j in 2:d) low <- pmin(low,P[,j])
    if(greeks) {
      delta <- exp(-.03)*(low>100 & low==P[,1])*P[,1]/100
      return(cbind(delta,gamma=delta*(drop(x%*%score)-1)/100))
    }
    y <- if(put) pmax(100-avg,0) else pmax(low-100,0)
    if(controls>0 || target=="geo"){
      geo <- 100*exp(rowMeans(x)+.01)
      g <- if(put) pmax(100-geo,0) else pmax(geo-100,0)
      if(target=="geo") y <- g
    }
    v <- matrix(y,ncol=1)
    if(controls>=1) v <- cbind(v,g)
    if(controls>=2) v <- cbind(v,rowMeans(pmax(P-100,0)))
    if(controls==3) v <- cbind(v,pmax(pmin(P[,1],P[,2])-100,0))
    exp(-.03)*v
  }
  t0 <- clock(); m <- N/2; s <- Q <- 0
  for(start in seq(1,m,by=batch)){
  
    size <- min(batch,m-start+1)
    x <- matrix(rnorm(size*d),size)%*%L
    v <- (eval_pay(x)+eval_pay(-x))/2
    s <- s+colSums(v); Q <- Q+crossprod(v)
  }
  V <- (Q-tcrossprod(s)/m)/(m-1); est <- s/m; se <- sqrt(diag(V)/m)
  if(controls>0){
    beta <- solve(V[-1,-1,drop=FALSE],V[-1,1])
    est <- est[1]-sum(beta*(est[-1]-known[1:controls]))
    se <- sqrt(max(0,V[1,1]-sum(beta*V[-1,1]))/m)
  }
  data.frame(d,put,N,controls,quantity=if(greeks)c("delta","gamma") else target,
             estimate=unname(est),se=unname(se),seconds=clock()-t0)
}
fit_factor <- function(C){
  a <- sqrt(pmin(.99,pmax(.01,(rowSums(C)-1)/(nrow(C)-1))))
  for(i in 1:200){
    diag(C) <- a^2; e <- eigen(C,symmetric=TRUE)
    b <- abs(e$vectors[,1])*sqrt(max(0,e$values[1]))
    if(max(abs(b-a))<1e-12) {a <- b; break}
    a <- b
  }
  F <- tcrossprod(a); diag(F) <- 1; F
}
# The long references and validation runs use independent L'Ecuyer streams.
# Pool pair sums and cross-products before fitting the control coefficient.
# Fixed job sizes make results independent of the worker count.
block_mc <- function(stream,L,pairs,put) {
  assign(".Random.seed",stream,envir=.GlobalEnv)
  d <- nrow(L); s <- V <- 0
  for(i in seq(1,pairs,by=12500)){
    n <- min(pairs-i+1,12500)
    x <- matrix(stats::rnorm(n*d),n)%*%L
    if(put){
      f <- exp(x); g <- exp(rowMeans(x))
      pay <- function(a) pmax(1-exp(.01)*a,0)
      y <- cbind(pay(rowMeans(f))+pay(rowMeans(1/f)),pay(g)+pay(1/g))
    } else {
      lo <- hi <- x[,1]
      for(j in 2:d){
        lo <- pmin(lo,x[,j])
        hi <- pmax(hi,x[,j])
      }
      y <- matrix(pmax(expm1(.01+lo),0)+pmax(expm1(.01-hi),0),ncol=1)
    }
    y <- 50*exp(-.03)*y
    s <- s+colSums(y); V <- V+crossprod(y)
  }
  c(s,V)
}
environment(block_mc) <- baseenv()
large_mc <- function(C,paths,put,seed,cluster){
  d <- nrow(C); L <- chol(.04*C)
  group <- if(paths>=1e6) 5e5 else 2500
  m <- paths/2; K <- m/group
  stopifnot(K==as.integer(K))
  old <- RNGkind(); on.exit(do.call(RNGkind,as.list(old)))
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  streams <- vector("list",K); streams[[1]] <- .GlobalEnv$.Random.seed
  if(K>1) for(i in 2:K) streams[[i]] <- parallel::nextRNGStream(streams[[i-1]])
  pieces <- split(streams,ceiling(seq_len(K)/max(100,ceiling(K/10))))
  parts <- NULL
  for(i in seq_along(pieces)){
    if(is.null(cluster)) a <- lapply(pieces[[i]],block_mc,L=L,pairs=group,put=put)
    else a <- parallel::parLapply(cluster,pieces[[i]],block_mc,L=L,pairs=group,put=put)
    parts <- c(parts,a)
    if(length(pieces)>1) report("  MC ",round(100*i/length(pieces)),"%")
  }
  v <- Reduce("+",parts); k <- 1L+as.integer(put)
  s <- v[1:k]; avg <- s/m
  V <- (matrix(v[-(1:k)],k)-tcrossprod(s)/m)/(m-1)
  if(put) {
    beta <- V[1,2]/V[2,2]
    estimate <- avg[1]-beta*(avg[2]-geometric(C,TRUE))
    se <- sqrt((V[1,1]-beta*V[1,2])/m)
  } else {
    estimate <- avg[1]; se <- sqrt(V[1,1]/m)
  }
  list(estimate=unname(estimate),se=unname(se))
}

if(section!="repricing"){
cl <- NULL
if(workers>1) {
  cl <- tryCatch(parallel::makePSOCKcluster(workers),error=function(e) {
    report("Serial fallback: ",conditionMessage(e)); NULL
  })
  if(!is.null(cl)) on.exit(parallel::stopCluster(cl),add=TRUE)
}
report("Reference and validation workers: ",if(is.null(cl)) 1 else length(cl))
# 2. Validation and baseline experiments
report("Consistency checks")
record <- function(name,row) {
  save_rows("Checks",row)
  report(row$test, if(row$passed) " OK" else " FAILED")
}
if(!quick) {
  check <- function(test,x,y,tol){
    a <- data.frame(test,x=unname(x),y=unname(y),tol,passed=abs(x-y)<=tol)
    record("checks",a); stopifnot(a$passed)
  }
  for(p in c(FALSE,TRUE)){
    check(paste("one asset",p),price(diag(1),p,damp=3),geometric(diag(1),p),1e-6)
    C <- ar1(3,.6)
    check(paste("direct",p),price(C,p)$price,price(C,p,full=TRUE),1e-6)
  }
  set.seed(12)
  check("Johnson",johnson(common(2)),reference(2)[1],1e-6)
  C <- common(5)
  for(p in c(FALSE,TRUE)){
    v <- price(C,p)$price
    if(!p) check("quadrature",v,reference(5)[1],1e-5)
    a <- mc(C,4e6,p,as.integer(p),1)
    check(paste("MC",p),a$estimate,v,3*a$se)
    a <- mc(C,4e6,p,0,2,target="geo")
    check(paste("geometric",p),a$estimate,geometric(C,p),3*a$se)
  }
  z <- sapply(0:19,function(i){
    a <- mc(common(8),4e6,seed=i)
    (a$estimate-reference(8)[1])/a$se
  })
  check("MC z mean",mean(z),0,.7)
  check("MC z sd",sd(z),1.1,.5)
} else {
  stopifnot(abs(price(common(2))$price-reference(2)[1])<1e-5)
}
for(d in dims){
  C <- common(d)
  ref <- reference(d,n=180)
  for(p in c(FALSE,TRUE)){
    label <- if(p) "Basket put" else "Worst-of call"
    report("Baseline and controls: ",label,", d=",d)
    a <- price(C,p)
    plain <- mc(C,N,p,seed=100+d)
    ms <- do.call(rbind,lapply(if(p) 0:1 else c(0,2,if(d>2)3),function(k)
      mc(C,4*N,p,k,200+d+10*k)))
    ms$se_1m <- ms$se*sqrt(ms$N/1e6)
    ms$seconds_1m <- ms$seconds*1e6/ms$N
    ms$seconds_1e4 <- ms$seconds*(ms$se/1e-4)^2
    ms$seconds_1e5 <- ms$seconds*(ms$se/1e-5)^2
    save_rows("03_Controls",ms)
    if(!p){
      m <- mc(C,N,seed=600+d,greeks=TRUE)
      tt <- c(a$delta,a$gamma)
      save_rows("06_Greeks",data.frame(d,greek=m$quantity,TT=tt,reference=unname(ref[2:3]),
        MC=m$estimate,SE=m$se,relative_error=abs(tt/unname(ref[2:3])-1)))
      v <- ref[1]; se <- NA_real_
    } else {
      report("Basket reference, d=",d,", ",nref," paths")
      m <- large_mc(C,nref,TRUE,700+d,cl)
      v <- m$estimate; se <- m$se
    }
    save_rows("01_Prices",data.frame(option=label,a,reference=v,ref_se=se,
      abs_diff=abs(a$price-v),mc_price=plain$estimate,mc_se=plain$se,mc_seconds=plain$seconds))
    report("TT price ",round(a$price,8)," | reference ",round(v,8))
    # Vary one numerical parameter at a time. Reuse the baseline.
    if(!quick || d==2){
      settings <- data.frame(n=c(128,96,96,96,96),h=c(.45,rep(.6,4)),
        damp=c(1.5,2,1,1.5,1.5),eps=c(1e-8,1e-8,1e-8,1e-10,1e-6))
      for(i in seq_len(if(d %in% c(5,10)) 5 else 1)){
        report("Grid / tolerance test ",i,", d=",d,", ",label)
        b <- do.call(price,c(list(C=C,put=p),as.list(settings[i,])))
        save_rows("02_Robustness",data.frame(option=label,b,change=abs(b$price-a$price)))
      }
    }
  }
}
# 3. Dependence experiments. Record memory limits separately from numerical results.
measure <- function(C,label){
  gc()
  report(label)
  tryCatch({
    setTimeLimit(elapsed=1800,transient=FALSE)
    price(C,n=grid_n(C),cross=1e-8)
  },error=function(e){
    report("Incomplete: ",label," | ",conditionMessage(e))
    save_rows("Exceptions",data.frame(case=label,reason=conditionMessage(e)))
    NULL
  },finally=setTimeLimit(cpu=Inf,elapsed=Inf))
}
design <- list(common=common,ar=ar1,grouped=sectors,mixed=function(d) sectors(d,TRUE))
for(s in names(design)){
  for(d in if(quick) 4 else if(s=="mixed") c(4,6,8) else seq(4,12,2)){
    C <- design[[s]](d)
    a <- measure(C,paste(s,d))
    if(is.null(a)) {
      # Keep the independent Monte Carlo and Johnson results even if TT fails.
      a <- data.frame(d,put=FALSE,n=grid_n(C),h=.6,damp=1.5,eps=1e-8,cross=1e-8,
        price=NA_real_,delta=NA_real_,gamma=NA_real_,rank=NA_integer_,rankP=NA_integer_,
        profile=NA_character_,seconds=NA_real_,tPhi=NA_real_,tP=NA_real_,tSum=NA_real_,diagnostic=NA_real_)
    }
    if(d==6 || quick){
      set.seed(300)
      report("Normal probability reference, ",s)
      v <- johnson(C,if(quick) 10000 else 4e6*d)
      m <- mc(C,N,seed=300)
      save_rows("04_Correlation",data.frame(structure=s,a,reference=v,abs_diff=abs(a$price-v),
        mc_price=m$estimate,mc_se=m$se,mc_seconds=m$seconds))
    }
    m <- mc(C,4*N,seed=400+d)
    report("MC validation: ",s,", d=",d)
    check_id <- match(s,names(design))
    val <- large_mc(C,nval,FALSE,900+5*(check_id-1)+(d-4)/2,cl)
    save_rows("07_Scaling",data.frame(structure=s,a,mc=m$estimate,mc_se=m$se,
      validation=val$estimate,validation_se=val$se,z=(a$price-val$estimate)/val$se))
  }
}
for(nobs in if(quick) 0 else c(0,250,1000,5000)){
  C <- common(6); set.seed(500)
  if(nobs>0) C <- cor(matrix(rnorm(nobs*6),ncol=6,byrow=TRUE)%*%chol(C))
  for(fit in c(FALSE,TRUE)){
    B <- if(fit) fit_factor(C) else C
    a <- measure(B,paste("Sample size",nobs,"factor fit",fit))
    if(!is.null(a)) save_rows("05_Estimated",data.frame(nobs,fit,avg=mean(B[upper.tri(B)]),a))
  }
}
# 4. Additional diagnostics for the text and appendix
for(rho in c(0,.2,.5,.8,.95)){
  n <- grid_n(common(2,rho)); u <- .6*((1:n)-(n+1)/2)
  s <- svd(exp(-.02*(outer(u^2,u^2,"+")+2*rho*outer(u,u))),nu=0,nv=0)$d
  report("Two assets: rho=",rho,", n=",n,", ranks (1e-8,1e-4)=",rk(s,1e-8),", ",rk(s,1e-4))
}
for(rho in c(.3,.4,.45,.5,.55,.6,.7))
  report("Six assets: rho=",rho,", reference=",round(reference(6,rho)[1],9))
}
if(section=="repricing" || (section=="all" && !quick)){
# End-to-end timing at fixed model parameters. Reprice the first asset only.
d <- 15L; C <- common(d); spots <- seq(85,115,by=.5)
# Independent Gauss-Hermite / Legendre benchmark for the asymmetric spot
benchmark <- function(nodes){
  rule <- function(b) {
    M <- matrix(0,length(b)+1,length(b)+1)
    M[cbind(seq_along(b),seq_along(b)+1)] <- b
    e <- eigen(M+t(M),symmetric=TRUE)
    list(x=e$values,w=e$vectors[1,]^2)
  }
  z <- rule(sqrt(seq_len(nodes-1))); i <- seq_len(2*nodes-1)
  t <- rule(i/sqrt(4*i^2-1)); b <- .2/sqrt(2)
  x <- outer(.01+b*z$x,t$x+1,"-")/b
  v <- outer(z$w,2*t$w*100*exp(t$x+1-.03))*pnorm(x)^(d-1)
  t(vapply(spots,function(s) {
    xs <- x+log(s/100)/b
    c(price=sum(v*pnorm(xs)),delta=sum(v*dnorm(xs))/(b*s))
  },numeric(2)))
}
# The path payoff as a function of spot s is
# max(s*F-K,0) - max(s*F-M,0), only on paths with M>K.
# F denotes the gross return on asset 1, M the lowest terminal price of assets 2:d.
# Sorting the two breakpoints once permits price and delta lookup by binary search.
mc_setup <- function(N,seed){
  set.seed(seed); L <- chol(.04*C)
  pieces <- vector("list",N/50000)
  for(i in seq_along(pieces)){
    X <- matrix(rnorm(25000*d),25000)%*%L
    X <- rbind(X,-X)
    M <- 100*exp(.01+do.call(pmin,as.data.frame(X[,-1])))
    F <- exp(.01+X[,1]); j <- which(M>100)
    pieces[[i]] <- cbind(F[j],M[j])
  }
  P <- do.call(rbind,pieces)
  knots <- c(100/P[,1],P[,2]/P[,1]); ix <- order(knots)
  slopes <- c(P[,1],-P[,1])[ix]*exp(-.03)/N
  K <- knots[ix]; D <- c(0,cumsum(slopes)); H <- c(0,cumsum(-K*slopes))
  function(s) {
    j <- findInterval(s,K)+1L
    cbind(price=s*D[j]+H[j],delta=D[j])
  }
}
bench <- function(f) {
  ignore <- f(spots)
  median(replicate(5,{
    t <- clock()
    for(i in 1:500) f(spots)
    (clock()-t)/500
  }))
}
ref <- benchmark(180); check <- benchmark(120)
stopifnot(max(abs(ref-check))<1e-8)
report("15-asset repricing: three TT builds and 20 independent MC seeds")
tt_runs <- mc_runs <- list()
for(method in c("TT","MC")){
  count <- if(method=="TT") 3L else 20L
  for(i in seq_len(count)){
    gc()
    t0 <- clock()
    fun <- if(method=="TT") price(C,cache=TRUE) else mc_setup(1e6,614+i)
    seconds <- clock()-t0
    values <- fun(spots)
    if(method=="TT") {
      stopifnot(max(abs(values[31,]-c(.5084712852,.0049122208)))<1e-6)
      tt_runs[[i]] <- values
    } else mc_runs[[i]] <- values
    # Change in model value less the initial delta hedge. Static spot shock.
    loss <- function(a) (a[,1]-a[31,1])-a[31,2]*(spots-100)
    timing <- data.frame(method=method,run=i,setup_seconds=seconds,
      seconds_per_61=bench(fun),max_price_error=max(abs(values[,1]-ref[,1])),
      max_delta_error=max(abs(values[,2]-ref[,2])),
      max_hedge_error=max(abs(loss(values)-loss(ref))),
      delta100=values[31,2],hedge95=loss(values)[21],ref_hedge95=loss(ref)[21])
    save_rows("08_Repricing",timing)
    report(method," run ",i," / ",count)
  }
}
v <- tt_runs[[1]]
w <- Reduce("+",mc_runs)/length(mc_runs)
save_rows("09_Spots",data.frame(spot=spots,reference=ref[,1],TT=v[,1],mean_MC=w[,1],
           delta_ref=ref[,2],delta_tt=v[,2],mean_delta_mc=w[,2]))

}
# Sampling distribution of the mean pairwise correlation under the baseline
if(section!="repricing" && !quick){
  for(n in c(250,1000,5000)){
    set.seed(151)
    means <- apply(rWishart(10000,n-1,common(6)),3,
                   function(A) mean(cov2cor(A)[upper.tri(A)]))
    report("Sample size ",n,", 95% simulation range for mean correlation: ",
           paste(round(quantile(means,c(.025,.975)),5),collapse=" to "))
  }
}
report(if(file.exists(file.path(dest,"Exceptions.csv"))) "Finished with exceptions. See Exceptions.csv." else "Finished.")
message("Results: ",dest)
})()
