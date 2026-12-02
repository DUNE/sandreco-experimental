# Doxygen input filter for the Markdown pages (FILTER_PATTERNS in Doxyfile.in).
# Doxygen does not resolve a Markdown link to a section of another page, [text](page.md#anchor): it writes the
# href as it is, and the link is dead in the HTML. This rewrites the links to the explicit anchors of the Kalman
# pages, [text](page.md#kalman-...) or [text](#kalman-...), into \ref commands, which Doxygen resolves across pages.
# The sources keep the Markdown links, which GitLab renders. Link texts must not contain quotes.
s/\[([^]]+)\]\(([A-Za-z0-9_./-]*\.md)?#(kalman-[A-Za-z0-9-]+)\)/\\ref \3 "\1"/g
