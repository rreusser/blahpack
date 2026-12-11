// target: lib/lapack/dlarrk/lib/base.js
// expect: stdlibLn
import ln from '@stdlib/math/base/special/ln/lib/index.js';

function itmax( tnorm, pivmin ) {
	return ( ( ln( tnorm + pivmin ) - ln( pivmin ) ) / ln( 2.0 ) ) | 0;
}

export default itmax;
