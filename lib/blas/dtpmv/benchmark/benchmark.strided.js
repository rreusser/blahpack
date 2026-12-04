/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dtpmv from './../lib/strided.js';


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
* @param {PositiveInteger} len - array length
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	const N = len;
	const AP = uniform( ( N * ( N + 1 ) ) / 2, -10.0, 10.0, options );
	const xInit = uniform( N, -10.0, 10.0, options );
	const x = new Float64Array( xInit.length );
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
			// Restore the array repeated in-place calls would grow to Inf/NaN:
			x.set( xInit );
			y = dtpmv( 'upper', 'no-transpose', 'non-unit', N, AP, 1, 0, x, 1, 0 );
			if ( Number.isNaN( y[ i % y.length ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y[ 0 ] ) ) {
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
	const max = 3; // 10^max (a packed matrix of order N holds N*(N+1)/2 elements)

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
