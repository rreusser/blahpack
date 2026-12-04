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
import dgetc2 from './../../dgetc2/lib/strided.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlatdf from './../lib/strided.js';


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
	const Z = uniform( N * N, -10.0, 10.0, options );
	const RHS = uniform( N, -10.0, 10.0, options );
	const IPIV = new Int32Array( N );
	const JPIV = new Int32Array( N );
	let k;

	// Make `Z` diagonally dominant and replace it by its LU factorization with complete pivoting:
	for ( k = 0; k < N; k++ ) {
		Z[ k + ( k * N ) ] += 20.0 * N;
	}
	dgetc2( N, Z, N, 1, 0, IPIV, 1, 0, JPIV, 1, 0 );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		const rdsum = new Float64Array( 1 );
		const rdscal = new Float64Array( 1 );
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			rdsum[ 0 ] = 1;
			rdscal[ 0 ] = 1;
			dlatdf( 1, N, Z, N, 1, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
			y = rdsum[ 0 ];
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
