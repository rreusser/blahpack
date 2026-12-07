/**
* Reference-exact mode in tests (ticket 0152, docs/optimization-policy.md).
*
* Translations compute mixed real/complex arithmetic with lib/mixed.js: componentwise by default, gfortran's full
* complex operation (lib/mixed-exact.js) when the suite runs as `npm run test:exact` (node --import
* ./bin/exact-mode.mjs). The two differ only in the sign of a zero part and in Inf against NaN, but a flipped zero can
* reach a branch cut (a complex SQRT or division) and pick another, equally valid result.
*
* - `EXACT` is true in the reference-exact mode.
* - `EXACT_ONLY` is a `node:test` skip option for a test that asserts reference behavior a componentwise product does
*   not have: `test( 'name', { 'skip': EXACT_ONLY }, fn )`.
* - `assertReference( actual, hex, msg )` compares doubles with a Fortran fixture's IEEE bit patterns: bit for bit in
*   the exact mode; by value otherwise, +0 equal to -0, so it holds wherever only the sign of a zero can differ.
*   In both modes any NaN matches any NaN: the sign and payload of a NaN that an operation creates are the
*   processor's (arm64 gives 7FF8000000000000, x86 FFF8000000000000), so the fixtures' NaN bits, made on arm64,
*   cannot hold on every machine.
*/

import assert from 'node:assert/strict';
import mixed from '../../lib/mixed.js';

const EXACT = mixed.exact;
const EXACT_ONLY = EXACT ? false : 'asserts reference-exact mixed real/complex arithmetic: npm run test:exact (ticket 0152)';

const VIEW = new DataView( new ArrayBuffer( 8 ) );

function toHex( x ) {
	VIEW.setFloat64( 0, x );
	return VIEW.getBigUint64( 0 ).toString( 16 ).toUpperCase().padStart( 16, '0' );
}

function fromHex( hex ) {
	VIEW.setBigUint64( 0, BigInt( '0x' + hex ) );
	return VIEW.getFloat64( 0 );
}

/**
* Asserts that doubles match a Fortran fixture's bit patterns: bit for bit in the exact mode, by value otherwise; any
* NaN matches any NaN.
*
* @param {Collection<number>} actual - actual values
* @param {Array<string>} expected - expected IEEE 754 bit patterns, 16 hex digits each
* @param {string} msg - assertion message
*/
function assertReference( actual, expected, msg ) {
	let a;
	let e;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		a = actual[ i ];
		e = fromHex( expected[ i ] );
		if ( Number.isNaN( a ) && Number.isNaN( e ) ) {
			continue;
		}
		if ( EXACT ) {
			assert.equal( toHex( a ), expected[ i ].toUpperCase(), msg + '[' + i + ']' );
			continue;
		}
		assert.ok( a === e || ( Number.isNaN( a ) && Number.isNaN( e ) ), msg + '[' + i + ']: expected ' + e + ', got ' + a );
	}
}

export { EXACT, EXACT_ONLY, assertReference, toHex, fromHex };
