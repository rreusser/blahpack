// target: lib/blas/dtrsv/lib/strided.js
// expect: mangled into `_`
/**
* Solves one of the systems of equations A·x = b or Aᵀ·x = b, using alternative indexing semantics.
*
*   A_x = b,  or  A__T_x = b
*
* @param {number} N - number of elements
* @returns {number} `N`
*/
function strided( N ) {
	return N;
}
export default strided;
