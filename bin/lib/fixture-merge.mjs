/**
* Merging a Fortran fixture case into a module's per-case JSON fixture
* (bin/sync-fixtures.mjs).
*
* Numbers come from the Fortran; everything else stays as the JSON has it. Some
* modules map Fortran outputs when they split (EQUED 'N' → 'none', a flag → a
* boolean) or drop or add keys, so only a number replaces a number. A value the
* Fortran printed as bits (`Z16.16`: sixteen hex digits, the form the signed-zero
* cases use) counts as a number. A numeric array whose length changed (the
* program changed its case) is taken whole.
*/

const HEX_BITS = /^[0-9A-Fa-f]{16}$/;

function isNumeric( v ) {
	return typeof v === 'number' || ( typeof v === 'string' && HEX_BITS.test( v ) );
}

function merge( have, fortran ) {
	if ( isNumeric( have ) && isNumeric( fortran ) && typeof have === typeof fortran ) {
		return fortran;
	}
	if ( Array.isArray( have ) && Array.isArray( fortran ) ) {
		if ( have.length !== fortran.length ) {
			const numeric = ( a ) => a.every( isNumeric );
			return ( numeric( have ) && numeric( fortran ) ) ? fortran : have;
		}
		return have.map( ( v, i ) => merge( v, fortran[ i ] ) );
	}
	if ( have && fortran && typeof have === 'object' && typeof fortran === 'object' && !Array.isArray( have ) && !Array.isArray( fortran ) ) {
		const out = {};
		for ( const k of Object.keys( have ) ) {
			out[ k ] = ( k in fortran ) ? merge( have[ k ], fortran[ k ] ) : have[ k ];
		}
		return out;
	}
	return have;
}

export { merge };
