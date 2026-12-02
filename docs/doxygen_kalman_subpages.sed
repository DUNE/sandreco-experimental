# Doxygen input filter for docs/kalman/README.md (FILTER_PATTERNS in Doxyfile.in).
# The list of pages, "- [Title](page.md): description", becomes a list of \subpage commands, so that the Kalman pages
# are children of README.md in the Doxygen page tree. The page anchor of page.md is kalman_page.
s/^- \[([^]]+)\]\(([a-z_]+)\.md\):/- \\subpage kalman_\2 "\1":/
s/\\subpage kalman_kalman_/\\subpage kalman_/
