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
import dstebz from './../../dstebz/lib/strided.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zstein from './../lib/strided.js';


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
	const d = uniform( N * N, -10.0, 10.0, options );
	const e = uniform( N * N, -10.0, 10.0, options );
	const w = uniform( N * N, -10.0, 10.0, options );
	const IBLOCK = new Int32Array( N * N );
	const ISPLIT = new Int32Array( N * N );
	const Z = new Complex128Array( uniform( 2 * ( N * N ), -10.0, 10.0, options ) );
	const WORK = uniform( (4 * N * N) + (64 * N), -10.0, 10.0, options );
	const IWORK = new Int32Array( (4 * N * N) + (64 * N) );
	const IFAIL = new Int32Array( N * N );

	// Structured inputs: Eigenvalues of the tridiagonal matrix (DSTEBZ).
	const setupM = new Int32Array( 1 );
	const setupNsplit = new Int32Array( 1 );
	const setupWork = new Float64Array( 4 * N );
	const setupIwork = new Int32Array( 3 * N );
	dstebz( 'all', 'block', N, 0.0, 0.0, 1, N, 0.0, d, 1, 0, e, 1, 0, setupM, setupNsplit, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, setupWork, 1, 0, setupIwork, 1, 0 );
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
			out = zstein( N, d, 1, 0, e, 1, 0, N, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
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
