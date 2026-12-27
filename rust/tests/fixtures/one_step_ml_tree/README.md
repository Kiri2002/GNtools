These executable shell stubs are used by the Rust tests to verify the
MUSCLE -> trimAL -> IQ-TREE command construction and pipe order without
running the real programs. They record their argument lists in `calls.log`
next to the copied stub. `muscle-v5` is the MUSCLE v5 variant used to test
version detection.
