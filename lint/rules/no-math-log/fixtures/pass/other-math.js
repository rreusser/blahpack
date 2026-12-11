// target: lib/lapack/dlasdt/lib/base.js
function depth( n ) {
	return Math.log10( n ) + Math.log2( n ) + Math.sqrt( n );
}

export default depth;
