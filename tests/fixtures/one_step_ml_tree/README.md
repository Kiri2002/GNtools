These executable shell stubs are used by the Rust tests to verify the
trimAL and IQ-TREE command construction and pipe order without running the
real programs. The MUSCLE stage is the in-process `muscle` Rust crate. The
stubs record their argument lists in `calls.log` next to the copied stub.
