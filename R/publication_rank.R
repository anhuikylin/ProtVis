# Portable R model of the x86-simd-sort partition and bitonic comparison
# order used by the study (Intel 6a7a01da, see inst/NOTICE-x86-simd-sort).
# Only exact ties depend on this order. No hardware-specific code is needed.
.pv_pub_order <- function(x) {
  stopifnot(all(is.finite(x)))
  if (!anyDuplicated(x)) return(order(x,decreasing=TRUE))
  small <- function(ids) {
    n <- length(ids)
    if (n <= 1L || !anyDuplicated(x[ids])) return(ids[order(x[ids])])
    size <- 2^ceiling(log2(n))
    length(ids) <- size
    lane <- seq_len(size)-1L
    for (width in 2^seq_len(log2(size))) {
      step <- width
      while (step > 1) {
        i <- lane[lane %% step < step/2]
        j <- if (step == width) i + width-1L-2L*(i %% width) else i + step/2
        l <- i+1L
        r <- j+1L
        swap <- !is.na(ids[r]) & (is.na(ids[l]) | x[ids[l]] > x[ids[r]])
        ids[c(l[swap],r[swap])] <- ids[c(r[swap],l[swap])]
        step <- step/2
      }
    }
    ids[seq_len(n)]
  }
  partition <- function(ids,depth) {
    n <- length(ids)
    if (n <= 256L) return(small(ids))
    if (depth == 0L) return(ids[order(x[ids])])
    pivot <- sort(x[ids[1L+(1:8)*((n-1L)%/%8L)]])[5L]
    left <- 1L
    right <- n
    for (j in seq_len(n %% 32L)) {
      if (x[ids[left]] < pivot) left <- left+1L else {
        ids[c(left,right)] <- ids[c(right,left)]
        right <- right-1L
      }
    }
    blocks <- matrix(ids[left:right],32L)
    lo <- 2L
    hi <- ncol(blocks)-1L
    balance <- 0L
    for (j in seq_len(ncol(blocks))) {
      if (lo <= hi) {
        if (balance < 0L) {
          idx <- hi
          hi <- hi-1L
          balance <- balance+32L
        } else {
          idx <- lo
          lo <- lo+1L
          balance <- balance-32L
        }
      } else idx <- if (j == ncol(blocks)) ncol(blocks) else 1L
      for (start in c(1L,9L,17L,25L)) {
        chunk <- blocks[start:(start+7L),idx]
        low <- x[chunk] < pivot
        count <- sum(low)
        ids[left-1L+seq_len(count)] <- chunk[low]
        ids[right+1L-rev(seq_len(8L-count))] <- chunk[!low]
        left <- left+count
        right <- right-(8L-count)
        balance <- balance+2L*count-8L
      }
    }
    if (left == 1L) return(ids[order(x[ids])])
    a <- ids[seq_len(left-1L)]
    b <- ids[left:n]
    c(partition(a,depth-1L),if (max(x[b]) == pivot) b else partition(b,depth-1L))
  }
  rev(partition(rev(seq_along(x)),2L*floor(log2(length(x)+1))))
}
