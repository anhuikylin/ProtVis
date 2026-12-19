# PCG XSL RR 128/64. Eight little-endian base-65536 limbs keep all
# intermediate products exactly representable in a double.
.pv_affine <- function(x, a, b) {
  carry <- 0
  for (i in 1:8) {
    total <- carry + b[[i]]
    for (j in seq_len(i)) total <- total + x[[j]] * a[[i-j+1L]]
    carry <- floor(total / 65536)
    xout <- total - carry * 65536
    if (i == 1L) out <- vector("list",8L)
    out[[i]] <- xout
  }
  out
}

.pv_pcg42 <- function() {
  # SeedSequence(42) initial state and odd stream increment, after seeding.
  x <- as.list(c(2760,26758,31901,44220,36650,39033,20327,52900))
  b <- as.list(c(44031,36133,62178,26314,16750,51624,21558,64080))
  a <- as.list(c(63045,40908,57188,17285,23972,8134,60677,9056))
  zero <- rep(0,8L)
  # Construct consecutive states by doubling the block and the jump stride.
  for (i in 1:16) {
    x <- Map(c, x, .pv_affine(x,a,b))
    b <- .pv_affine(b,a,b)
    a <- .pv_affine(a,a,zero)
  }
  x <- .pv_affine(x, c(63045,40908,57188,17285,23972,8134,60677,9056),
                  c(44031,36133,62178,26314,16750,51624,21558,64080))
  function() {
    # Rotate the xor of the high and low words, then emit low uint32 first.
    v <- unlist(Map(bitwXor,x[1:4],x[5:8]),use.names=FALSE)
    r <- floor(x[[8]] / 1024)
    block <- length(r)
    offset <- floor(r/16)
    shift <- 2^(r %% 16)
    parts <- lapply(0:3, function(i) {
      lo <- v[seq_len(block) + ((offset + i) %% 4)*block]
      hi <- v[seq_len(block) + ((offset + i + 1) %% 4)*block]
      floor(lo / shift) + (hi %% shift)*(65536 / shift)
    })
    x <<- .pv_affine(x,a,b)
    as.vector(rbind(parts[[1]]+65536*parts[[2]],parts[[3]]+65536*parts[[4]]))
  }
}

# Bounded uint32 draws with rejection. Consume the subsequent shuffle draws
# even though the sampled positions are sorted before scoring.
.pv_positions <- function(n, k, draws) {
  stopifnot(k > 0, k < n, n <= 2^20, draws > 0)
  stream <- .pv_pcg42()
  bounds <- c(seq.int(n-k+1L,n),rev(seq_len(k-1L)+1L))
  # A singleton range in Floyd's algorithm would consume no random number.
  stopifnot(all(bounds > 1))
  stride <- length(bounds)
  pending <- numeric()
  function(size) {
    need <- size * stride
    while (length(pending) < need) pending <<- c(pending,stream())
    scale <- 2^32
    limits <- rep(bounds,size)
    products <- pending[seq_len(need)] * limits
    repeat {
      result <- floor(products / scale)
      reject <- which(products - result*scale < scale %% limits)
      if (!length(reject)) break
      at <- reject[1]
      pending <<- pending[-at]
      if (length(pending) < need) pending <<- c(pending,stream())
      ix <- at:need
      products[ix] <- pending[ix]*limits[ix]
    }
    pending <<- pending[-seq_len(need)]
    z <- matrix(as.integer(result),stride,size)[seq_len(k),,drop=FALSE]
    # Floyd sampling. A repeated candidate selects the current upper bound.
    # Previous replacement values can themselves be drawn again.
    lapply(seq_len(size),function(i) {
      pos <- z[,i]
      if (anyDuplicated(pos)) {
        dup <- which(duplicated(pos))
        while (length(dup)) {
          j <- dup[1]
          pos[j] <- n-k+j-1L
          dup <- which(duplicated(pos))
        }
      }
      sort.int(pos, method="quick") + 1L
    })
  }
}
