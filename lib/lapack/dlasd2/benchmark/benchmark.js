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
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlasd2 from './../lib/dlasd2.js';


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
	const K = new Int32Array( N * N );
	const DInit = uniform( N * N, -10.0, 10.0, options );
	const D = new Float64Array( DInit.length );
	const ZInit = uniform( N * N, -10.0, 10.0, options );
	const Z = new Float64Array( ZInit.length );
	const UInit = uniform( N * N, -10.0, 10.0, options );
	const U = new Float64Array( UInit.length );
	const VTInit = uniform( N * N, -10.0, 10.0, options );
	const VT = new Float64Array( VTInit.length );
	const DSIGMAInit = uniform( N * N, -10.0, 10.0, options );
	const DSIGMA = new Float64Array( DSIGMAInit.length );
	const U2Init = uniform( N * N, -10.0, 10.0, options );
	const U2 = new Float64Array( U2Init.length );
	const VT2Init = uniform( N * N, -10.0, 10.0, options );
	const VT2 = new Float64Array( VT2Init.length );
	const IDXP = new Int32Array( N * N );
	const IDX = new Int32Array( N * N );
	const IDXC = new Int32Array( N * N );
	const IDXQ = new Int32Array( N * N );
	const COLTYP = new Int32Array( N * N );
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
			// Restore the arrays repeated in-place calls would grow to Inf/NaN:
			D.set( DInit );
			Z.set( ZInit );
			U.set( UInit );
			VT.set( VTInit );
			DSIGMA.set( DSIGMAInit );
			U2.set( U2Init );
			VT2.set( VT2Init );
			out = dlasd2( 'column-major', N, N, 1, K, D, 1, Z, 1, 1.0, 1.0, U, 4 * N, VT, 4 * N, DSIGMA, 1, U2, 4 * N, VT2, 4 * N, IDXP, 1, IDX, 1, IDXC, 1, IDXQ, 1, COLTYP, 1 );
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
