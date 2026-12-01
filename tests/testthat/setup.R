## go.obo is taken from the user cache directory, or downloaded there, as in
## a normal run. The parsed ontology and annotations of the tests are kept
## in a temporary cache directory, which receives a copy of go.obo.
go_obo <- gofer:::.ensure_go_obo(NULL, FALSE)
Sys.setenv(R_USER_CACHE_DIR = file.path(tempdir(), "gofer_cache"))
test_cache <- tools::R_user_dir("gofer", which = "cache")
dir.create(test_cache, recursive = TRUE, showWarnings = FALSE)
file.copy(go_obo, file.path(test_cache, "go.obo"))
