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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zpptrf from './../../zpptrf/lib/strided.js';
import zpptrs from './../../zpptrs/lib/strided.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zpprfs from './../lib/strided.js';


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
	const AP = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const AFP = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const B = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const X = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const FERR = uniform( N * N, -10.0, 10.0, options );
	const BERR = uniform( N * N, -10.0, 10.0, options );
	const WORK = new Complex128Array( uniform( 2 * ( (4 * N * N) + (64 * N) ), -10.0, 10.0, options ) );
	const RWORK = uniform( (4 * N * N) + (64 * N), -10.0, 10.0, options );
	let j;

	// Structured inputs: Refinement of a packed Cholesky solve (xPPTRF + xPPTRS).
	const APView = reinterpret( AP, 0 );
	for ( j = 0; j < N; j++ ) {
		APView[ 2 * ( j + ( ( j * ( j + 1 ) ) / 2 ) ) ] += 20.0 * N;
		APView[ ( 2 * ( j + ( ( j * ( j + 1 ) ) / 2 ) ) ) + 1 ] = 0.0;
	}
	reinterpret( AFP, 0 ).set( reinterpret( AP, 0 ) );
	zpptrf( 'upper', N, AFP, 1, 0 );
	reinterpret( X, 0 ).set( reinterpret( B, 0 ) );
	zpptrs( 'upper', N, N, AFP, 1, 0, X, 1, N, 0 );
	const XView = reinterpret( X, 0 );
	const XInit = XView.slice();
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let out, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			// Restore the structured inputs the routine overwrites:
			XView.set( XInit );
			out = zpprfs( 'upper', N, N, AP, 1, 0, AFP, 1, 0, B, 1, N, 0, X, 1, N, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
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
		bench( format( '%s:strided:N=%d', pkg, N ), f );
	}
}

main();
