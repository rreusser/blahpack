// target: lib/lapack/zfoo/lib/base.js
// A problem-sized array is another rule's business (no-internal-workspace-alloc).
function zfoo( N ) {
	const work = new Complex128Array( N );
	return work;
}

export default zfoo;
