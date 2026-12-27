test_that("source names, positions, modifiers and chain resolution survive",{
  v <- c("plasmenylPC (16:0/14:0)","plasmenylPC (20:0/17:0)",
         "plasmenylPE (16:0/18:1)","plasmenylPE (16:0/20:4)",
         "TAG(16:0_18:1_18:2)","PC 18:1(9Z)/16:0 [M+H]+","Cer(d18:1/16:0)",
         "PC O-16:0/14:0","PC P-16:0/14:0","PE 18:0/20:4","PE 18:0_20:4",
         "plasmanyl-PE(16:0/18:1)")
  a <- standardize_lipids(v)
  expect_identical(a$original_name,v)
  expect_identical(a$Molecule,c("PC P-16:0/14:0","PC P-20:0/17:0",
    "PE P-16:0/18:1","PE P-16:0/20:4","TG 16:0_18:1_18:2",v[6],
    "Cer d18:1/16:0",v[8:11],"PE O-16:0/18:1"))
  expect_equal(a$total_cl[1:4],c(30,37,34,36))
  expect_equal(a$total_cs[1:4],c(0,0,1,4))
  expect_equal(which(a$standard_duplicate),c(1,9))
  expect_identical(a$Molecule,standardize_lipids(a$Molecule)$Molecule)
  expect_identical(a$name_status[1:2],rep("standardized",2))
  expect_identical(a$name_status[6],"standard")
  expect_identical(a$adduct[6],"[M+H]+")
  expect_identical(a$positions[6],"(9Z)")
})
test_that("long chemical labels require exact approval and compatible chemistry",{
  n <- "SB N-(hexadecanoyl)-sphing-4-enine (d18:1/16:0)"
  x <- c(n,sub("16:0","18:0",n),sub("d18:1","d18:0",n),"unknown",NA,"PC 34:1p")
  a <- standardize_lipids(x)
  expect_identical(a$name_status,c("review","review","review","unrecognized","unrecognized","review"))
  expect_identical(a$proposed_name[1],"Cer d18:1/16:0")
  expect_true(all(is.na(a$proposed_name[-1])))
  expect_true(all(is.na(a$standardized_name)))
  expect_error(standardize_lipids(x,approve=x[2]),"Approval")
  expect_error(standardize_lipids(x,approve="Cer"),"Approval")
  b <- standardize_lipids(x,approve=n)
  expect_identical(b$original_name,x)
  expect_identical(b$Molecule[1],"Cer d18:1/16:0")
  expect_equal(b$total_cl[1],34)
  expect_equal(b$total_cs[1],1)
  expect_identical(b$Subclass_code[1],"SP0201")
  expect_identical(b$name_rule[1],"ceramide_approved")
  expect_true(is.na(b$Class[2]))
})
test_that("feature identity and approval history survive experiment updates",{
  n <- "SB N-(hexadecanoyl)-sphing-4-enine (d18:1/16:0)"
  v <- c("PC P-16:0/14:0","plasmenylPC (16:0/14:0)",n,"PE 34:1")
  x <- matrix(1:24,4,dimnames=list(v,letters[1:6]))
  d <- suppressWarnings(as_lipidomics_experiment(x))
  rowData(d)$istd[4] <- TRUE
  z <- standardize_lipids(d,approve=n)
  expect_identical(rowData(z)$original_name,v)
  expect_identical(assays(z),assays(d))
  expect_identical(rowData(z)$istd,rowData(d)$istd)
  expect_identical(rowData(z)$standard_duplicate,c(TRUE,TRUE,FALSE,FALSE))
  expect_identical(rowData(z)$name_status,rowData(standardize_lipids(z))$name_status)
  expect_identical(rownames(z),rownames(d))
  expect_identical(rowData(d)$Molecule,v)
  expect_identical(rowData(z)$Molecule[3],"Cer d18:1/16:0")
  z <- update_molecule_names(z,"PE 34:1","PE 36:1")
  expect_identical(rowData(z)$original_name,v)
})
