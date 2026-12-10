# `no-index-accessor`

Disallow small functions that compute an array index from strides (CONVENTIONS X10).

**Files:** every module source file

A helper such as

```js
function hij( r, c ) {
	return offsetH + ( ( r - 1 ) * strideH1 ) + ( ( c - 1 ) * strideH2 );
}
```

or a module-level `get2d( A, sA1, sA2, oA, i, j )` is a call at every element
access. V8's optimizing compiler inlines only a limited amount of bytecode into
each function, so in a hot loop dozens of these calls use up the budget and
other calls (`maxnum`, `minnum`, callees) stay real calls. Replacing them with
direct indexing in twelve modules made `dhseqr` 1.8 to 5.4 times as fast, and
`zhseqr` 20–36% faster, with bit-identical results (ticket 0164). Index
directly instead, with a 1-based base when the code counts from 1:

```js
const bH = oH - sH1 - sH2; // 1-based ( i, j ): bH + ( i * sH1 ) + ( j * sH2 )
H[ bH + ( i * sH1 ) + ( j * sH2 ) ] = 0.0;
```

`bin/codemod-inline-accessors.mjs <base.js> <name>[,<name>...]` performs the
rewrite for nested single-expression accessors and for module-level 1-based or
0-based linear index helpers.

The rule matches a function (declaration, expression or arrow, nested or
module-level) whose body is at most three straight-line statements (returns,
declarations, expressions: no loop or branch) and that computes, as a return
value, an array subscript or a declaration's initializer, a sum of

- an offset: a name or member (`offsetH`, `oA`, `o`), and
- a product of an expression in one of the function's parameters with a
  stride: a name beginning `s`, `stride`, `ld` or `inc` (any case), or a
  parameter (`( i - 1 ) * sA1`, `j * s2`, `2 * ( ( ii + jj * lda ) * sa )`).

It does not match:

- value helpers at an index the caller computed (`cabs1( v, idx )`,
  `v[ idx ] + v[ idx + 1 ]`): no product;
- arithmetic on parameters that are not strides (`cmul`'s `ar * br - ai * bi`)
  with no offset term;
- a packed-storage position times a stride with no offset added
  (`zhptrf`'s `iupp`), which the caller offsets;
- short functions whose statements are loops or branches (kernels such as
  `dtrmv`'s `upperColumns`).
