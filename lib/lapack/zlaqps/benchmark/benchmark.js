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
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zlaqps from './../lib/zlaqps.js';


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
* @param {PositiveInteger} N - problem size
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	const A = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const JPVT = new Int32Array( N * N );
	const TAU = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const VN1 = uniform( N * N, -10.0, 10.0, options );
	const VN2 = uniform( N * N, -10.0, 10.0, options );
	const AUXV = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const F = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		const kb = new Int32Array( 1 );
		let out, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			zlaqps( 'column-major', N, N, 0, N, kb, A, N, JPVT, 1, TAU, 1, VN1, 1, VN2, N, AUXV, 1, F, N );
			out = kb[ 0 ];
			if ( Number.isNaN( out ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( out ) ) {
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
	const max = 2; // 10^max

	for ( i = min; i <= max; i++ ) {
		N = pow( 10, i );
		f = createBenchmark( N );
		bench( format( '%s:N=%d', pkg, N ), f );
	}
}

main();
