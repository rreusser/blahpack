import fs from 'node:fs';
const rows = fs.readFileSync( process.argv[ 2 ], 'utf8' ).trim().split( '\n' ).map( ( l ) => l.split( ' ' ) );
const g = {};
for ( const [ , n, tr, lay, v, t ] of rows ) { const k = `${n} ${tr} ${lay}`; ( g[ k ] ||= { old: [], new: [] } )[ v ].push( +t ); }
const med = ( a ) => { a = a.slice().sort( ( x, y ) => x - y ); return a[ a.length >> 1 ]; };
console.log( '| n | op | layout | old us | new us | new/old |' ); console.log( '|---|---|---|---|---|---|' );
for ( const [ k, o ] of Object.entries( g ) ) { const [ n, tr, lay ] = k.split( ' ' ); const a = med( o.old ); const b = med( o.new ); console.log( `| ${n} | ${tr} | ${lay} | ${a.toPrecision( 4 )} | ${b.toPrecision( 4 )} | ${( b / a ).toFixed( 3 )} |` ); }
