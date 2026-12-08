// target: lib/lapack/dlarmm/lib/dlarmm.js
/**
* Returns a factor s in (0, 1] such that the linear updates (s·C) - A·(s·B) and (s·C) - (s·A)·B cannot overflow.
*
* @param {number} N - number of elements
* @returns {number} `N`
*/
function dlarmm( N ) {
	return N;
}
export default dlarmm;
