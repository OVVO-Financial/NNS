Trace a functionChoose…

Clear

- Partial moments
- Statistics
- Models

![](data:image/svg+xml;base64,PHN2ZyBpZD0ic2siIHJvbGU9Imdyb3VwIiBhcmlhLWxhYmVsPSJTYW5rZXkgZGlhZ3JhbTogY2FsbHMgYmV0d2VlbiAzNSBleHBvcnRlZCBOTlMgZnVuY3Rpb25zLCBmbG93aW5nIGZyb20gcGFydGlhbCBtb21lbnRzIG9uIHRoZSBsZWZ0IHRvIGZvcmVjYXN0aW5nIG1vZGVscyBvbiB0aGUgcmlnaHQiPjwvc3ZnPg==)

Columns follow call depth: a function sits one column right of the
deepest function it calls. Colour marks the family of the function being
called. Scroll sideways to see every column.

## 12 functions stand alone in R

They call no other exported function, and none calls them. Ten go
straight to compiled C++; NNS.moments and NNS.diff are plain R.

All 74 caller–callee pairs as a table

| Function called | Called by | Call sites | Where the calls are |
|-----------------|-----------|------------|---------------------|
