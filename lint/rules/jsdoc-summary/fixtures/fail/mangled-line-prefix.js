// target: lib/lapack/dlagtm/lib/strided.js
// expect: starts with `_`
/**
* Performs a matrix-matrix product of the form B := α·A·X + β·B, using alternative indexing semantics.
*
*   B := α·A·X + β·B    (trans = 'no-transpose')
_   B := α·Aᵀ·X + β·B   (trans = 'transpose')
*
* @param {number} N - number of elements
* @returns {number} `N`
*/
function strided( N ) {
	return N;
}
export default strided;
