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
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { format, reinterpret } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import ztpqrt from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Allocate a Complex128Array of length `n` filled with random values in `[-1, 1]`.
*
* @private
* @param {NonNegativeInteger} n - number of complex elements
* @returns {Complex128Array} packed complex array
*/
function randC( n ) {
	const out = new Complex128Array( n );
	reinterpret( out, 0 ).set( uniform( 2 * n, -1.0, 1.0, options ) );
	return out;
}

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - matrix dimension
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const nb = ( N >= 8 ) ? 8 : N;
	const A = randC( N * N );
	const B = randC( N * N );
	const T = randC( nb * N );
	const WORK = randC( nb * N );

	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			y = ztpqrt( N, N, 0, nb, A, 1, N, 0, B, 1, N, 0, T, 1, nb, 0, WORK, 1, 0 );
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
	let N, f, i;

	const min = 1; // 10^min
	const max = 2; // 10^max  (N=100 -> 100*100 = 10K complex per matrix; safe)

	for ( i = min; i <= max; i++ ) {
		N = pow( 10, i );
		f = createBenchmark( N );
		bench( format( '%s:strided:N=%d', pkg, N ), f );
	}
}

main();
