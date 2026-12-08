// node summarize.mjs timing.txt -> median per (n, tr, variant) and ratios
import fs from 'node:fs';
const rows = fs.readFileSync( process.argv[ 2 ], 'utf8' ).trim().split( '\n' ).map( ( l ) => l.split( /\s+/ ) );
const g = {};
for ( const [ , n, tr, v, t ] of rows ) ( ( g[ n + ' ' + tr ] ||= {} )[ v ] ||= [] ).push( +t );
const med = ( a ) => { a = a.slice().sort( ( x, y ) => x - y ); return a[ a.length >> 1 ]; };
console.log( '| n | op | ref us | current us | proto us | proto/current | current/ref |' );
console.log( '|---|---|---|---|---|---|---|' );
for ( const [ k, o ] of Object.entries( g ) ) {
	const [ n, tr ] = k.split( ' ' );
	const r = med( o.ref ), c = med( o.current ), p = med( o.proto );
	console.log( `| ${n} | ${tr} | ${r.toPrecision( 4 )} | ${c.toPrecision( 4 )} | ${p.toPrecision( 4 )} | ${( p / c ).toFixed( 3 )} | ${( c / r ).toFixed( 3 )} |` );
}
