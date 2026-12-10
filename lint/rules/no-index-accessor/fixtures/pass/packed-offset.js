// target: lib/lapack/zhptrf/lib/base.js
// A packed-storage position times a stride, with no offset added: the caller
// adds the offset. Its cost is the packed formula, not a strided index.
function iupp( i, j, sap ) {
	return ( ( i - 1 ) + ( ( j * ( j - 1 ) / 2 ) | 0 ) ) * sap;
}

export default iupp;
