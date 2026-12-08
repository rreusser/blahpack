import fs from 'node:fs';
const rows = fs.readFileSync( process.argv[ 2 ] || 'timing.txt', 'utf8' ).trim().split( '\n' ).map( ( l ) => l.split( ' ' ) );
const g = {};
for ( const [ , n, tr, lay, v, t ] of rows ) { const k = `${n} ${tr} ${lay}`; ( g[ k ] ||= {} )[ v ] ||= []; g[ k ][ v ].push( +t ); }
const med = ( a ) => { a = a.slice().sort( ( x, y ) => x - y ); return a[ a.length >> 1 ]; };
console.log( '| n | op | layout | old us | new us | new/old |' ); console.log( '|---|---|---|---|---|---|' );
for ( const [ k, v ] of Object.entries( g ) ) { const [ n, tr, lay ] = k.split( ' ' ); const o = med( v.old ), c = med( v.current ); console.log( `| ${n} | ${tr} | ${lay} | ${o.toPrecision( 4 )} | ${c.toPrecision( 4 )} | ${( c / o ).toFixed( 3 )} |` ); }
