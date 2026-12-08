// target: lib/lapack/dorm2l/lib/dorm2l.js
// expect: ellipsis
/**
* Overwrites C with Q·C, where Q = H(k) . . .
* H(2) H(1) as returned by dgeqlf.
*
* @param {number} N - number of elements
* @returns {number} `N`
*/
function dorm2l( N ) {
	return N;
}
export default dorm2l;
