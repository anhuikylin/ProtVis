testthat::test_that("trait statistics preserve observations and panel identity", {
  d <- data.frame(panel="test",trait="height",unit="cm",stage="VE",
                  group=rep(c("B73","Y12"),each=3),replicate=1:3,value=c(2,4,6,1,2,3))
  s <- .pf_compare(d)
  testthat::expect_equal(s$mean,c(4,2))
  testthat::expect_equal(s$sd,c(2,1))
  testthat::expect_equal(s$P[1],stats::t.test(c(2,4,6),1:3,var.equal=TRUE)$p.value)
  testthat::expect_error(.pf_compare(rbind(d,d[1,])),"Duplicate")
  testthat::expect_error(.pf_compare(d[-(1:2),]),"two measurements")
  path <- tempfile(fileext=".zip")
  .pf_zip(NULL,path,list(raw=d,stats=s),FALSE)
  testthat::expect_setequal(utils::unzip(path,list=TRUE)$Name,
    c("Fig6_S7_traits.pdf","Traits_summary.csv","Traits_raw.csv","Panels.txt"))
  testthat::expect_error(protvis_export_figures(file=path),"new ZIP")
  unlink(path)
})

testthat::test_that("metabolite rows stay grouped and Welch tests use raw observations", {
  d <- data.frame(variable_id=letters[1:4],name=LETTERS[1:4],family=c("a","b","a","a"))
  for(tissue in c("Shoot","Root")) for(stage in c("VE","V1","V2","V4"))
    for(g in c("B73","Y12")) for(i in 1:3)
      d[[paste(g,tissue,stage,i,sep="_")]] <- c(if(g=="B73") i else 2*i,1,2^i,4-i)
  d$B73_Root_V4_1[4] <- NA_real_
  m <- .pf_met(d)
  testthat::expect_equal(m$info$family,c("a","a","a","b"))
  testthat::expect_equal(unname(m$p[m$info$name=="A",1]),stats::t.test(1:3,2*(1:3))$p.value)
  testthat::expect_true(all(is.na(m$p[4,])))
  testthat::expect_equal(sum(is.na(m$z)),1)
  testthat::expect_equal(dim(.pf_met(d[1,,drop=FALSE])$p),c(1L,8L))
  testthat::expect_error(.pf_met(d[,-4]),"Missing sample")
})

testthat::test_that("enzyme summaries use stage-specific z and custom reactions", {
  d <- data.frame(GeneID=c("one","two"),"Enzyme Family"="X","Plotted in S5"=c("Yes","No"),check.names=FALSE)
  for(stage in c("VE-V2","V4-V8")) for(g in c("B73","Y12")) for(i in 1:3)
    d[[paste(paste("Raw",g),"Shoot",stage,i,sep="_")]] <- c(if(g=="B73") 2 else 8,1)
  z <- .pf_family(d,"S5")
  testthat::expect_equal(nrow(z$protein),1)
  testthat::expect_equal(z$family[[2]],-sqrt(5/6))
  edges <- data.frame(panel="S5",substrate="A",enzyme="X",product="B")
  testthat::expect_equal(.pf_path(z$family,"S5",edges),edges)
  testthat::expect_error(.pf_path(z$family,"S5",edges[,-2]),"Missing required")
})
