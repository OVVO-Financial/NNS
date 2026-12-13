Trace a functionChoose…

Clear

- Partial moments
- Statistics
- Models
- Defined from, no shared code

![](data:image/svg+xml;base64,PHN2ZyBpZD0ic2siIHJvbGU9Imdyb3VwIiBhcmlhLWxhYmVsPSJTYW5rZXkgZGlhZ3JhbTogY2FsbHMgYmV0d2VlbiA0MSBleHBvcnRlZCBOTlMgZnVuY3Rpb25zLCBmbG93aW5nIGZyb20gcGFydGlhbCBtb21lbnRzIG9uIHRoZSBsZWZ0IHRvIGZvcmVjYXN0aW5nIG1vZGVscyBvbiB0aGUgcmlnaHQuIERhc2hlZCBsaW5lcyBtYXJrIENvLkxQTSBhbmQgQ28uVVBNIGFzIGRlZmluZWQgZnJvbSBMUE0gYW5kIFVQTS4iPjwvc3ZnPg==)

Columns follow call depth: a function sits one column right of the
deepest function it calls or is defined from. Colour marks the family of
the function being called. Scroll sideways to see every column.

## 6 functions stand alone

They share no code with another exported function, in R or in C++. D.LPM
and D.UPM run kernels of their own, NNS.moments and NNS.diff are plain
R, nothing in R calls NNS.distance, and Co.UPM_nD shares one engine with
Co.LPM_nD and DPM_nD.

All 91 caller–callee pairs as a table

| Function called | Called by | Call sites | Where the calls are |
|-----------------|-----------|------------|---------------------|

The two dashed lines are not in the table: Co.LPM is defined from LPM,
and Co.UPM from UPM, but they share no code, so there are no call sites
to count.
