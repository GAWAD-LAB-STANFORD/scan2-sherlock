setHook(packageEvent("GenomeInfoDb", "onLoad"),
  function(...) options(UCSC.goldenPath.url="https://hgdownload.soe.ucsc.edu/goldenPath"))
