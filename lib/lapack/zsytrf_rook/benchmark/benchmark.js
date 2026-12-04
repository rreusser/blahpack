/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zsytrfRook from './../lib/zsytrf_rook.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} len - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	let i;
	const N = len;
	const A = new Complex128Array( N * N );
	const raw = uniform( 2 * N * N, -10.0, 10.0, options );
	for ( i = 0; i < 2 * N * N; i++ ) {
		reinterpret( A, 0 )[ i ] = raw[ i ];
	}
	const IPIV = new Int32Array( N );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, k;

		b.tic();
		for ( k = 0; k < b.iterations; k++ ) {
			y = zsytrfRook( 'row-major', 'upper', N, A, N, IPIV, 1, null );
			if ( Number.isNaN( y ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y ) ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let len, f, i;

	const min = 1; // 10^min
	const max = 2; // 10^max — keep small to avoid Complex128Array OOM (N=10^3 = 1M complex = 16 MB OK, N=10^4 = 100M complex = 1.6 GB)

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:len=%d', pkg, len ), f );
	}
}

main();
