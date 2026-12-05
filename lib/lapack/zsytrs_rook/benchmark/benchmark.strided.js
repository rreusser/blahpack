/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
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
import zsytrsRook from './../lib/strided.js';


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
	let data, i;
	const N = len;
	const A = new Complex128Array( N * N );
	data = uniform( 2 * N * N, -10.0, 10.0, options );
	reinterpret( A, 0 ).set( data );
	const B = new Complex128Array( N * N );
	data = uniform( 2 * N * N, -10.0, 10.0, options );
	reinterpret( B, 0 ).set( data );
	const IPIV = new Int32Array( N );
	for ( i = 0; i < N; i++ ) {
		IPIV[ i ] = i;
	}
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
			y = zsytrsRook( 'upper', N, N, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0 );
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
	const max = 3; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
