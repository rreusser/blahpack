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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex64Array from '@stdlib/array/complex64/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zlat2c from './../lib/zlat2c.js';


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
* @param {PositiveInteger} N - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	let i;
	const re = uniform( N * N, -10.0, 10.0, options );
	const im = uniform( N * N, -10.0, 10.0, options );
	const A = new Complex128Array( N * N );
	const SA = new Complex64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		A.set( [ re[ i ], im[ i ] ], i );
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let info, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			info = zlat2c( 'column-major', 'upper', N, A, N, SA, N );
			if ( Number.isNaN( info ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( info ) ) {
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
	let len, N, f, i;

	// Size as total-elements exponent, but map to N = sqrt(len) to bound allocation:
	const min = 1;
	const max = 3;
	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		N = Math.floor( Math.sqrt( len ) );
		if ( N < 1 ) {
			N = 1;
		}
		f = createBenchmark( N );
		bench( format( '%s:N=%d', pkg, N ), f );
	}
}

main();
