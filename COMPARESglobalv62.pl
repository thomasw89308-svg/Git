#!usr/bin/perl

#COMPARESv6.2 (vorher COMAPARESglobal)


#Hash zum Übersetzen der As in Werte zur Helixbildung
%helixwahrscheinlichkeiten = ('E', 1.59, 
'A', 1.41,
'L', 1.34,
'M', 1.30,
'Q', 1.27,
'K', 1.23,
'R', 1.21,
'F', 1.16,
'I', 1.09,
'H', 1.05,
'W', 1.02,
'D', 0.99,
'V', 0.90,
'T', 0.76,
'N', 0.76,
'C', 0.66,
'Y', 0.61,
'S', 0.57,
'G', -50,
'P', 0.1);

#___________________________________________________________________________________________________________________________________________________________________

#Hash zum Übersetzen der As in Werte zur Sheetbildung
%faltblattwahrscheinlichkeiten = ('E', 0.52, 
'A', 0.72,
'L', 1.22,
'M', 1.14,
'Q', 0.98,
'K', 0.69,
'R', 0.84,
'F', 1.33,
'I', 1.67,
'H', 0.80,
'W', 1.35,
'D', 0.39,
'V', 1.87,
'T', 1.17,
'N', 0.48,
'C', 1.40,
'Y', 1.45,
'S', 0.96,
'G', 0.58,
'P', 0.31);

#___________________________________________________________________________________________________________________________________________________________________

#Hash zum Übersetzen der As in Werte zur Loopbildung
%loopwahrscheinlichkeiten = ('E', 1.01, 
'A', 0.82,
'L', 0.57,
'M', 0.52,
'Q', 0.84,
'K', 1.07,
'R', 0.90,
'F', 0.59,
'I', 0.47,
'H', 0.81,
'W', 0.65,
'D', 1.24,
'V', 0.41,
'T', 0.96,
'N', 1.34,
'C', 0.54,
'Y', 0.76,
'S', 1.22,
'G', 1.77,
'P', 1.32);

#___________________________________________________________________________________________________________________________________________________________________

#Programm zum Laden der Sequenzen aus Textdokumentin ein Array (Jede Position im Array gibt eine PDZ-Domäne wieder): 
#Format: Proteinname(Abkürzung)+PDZ-Nummer(Zweistellig)-AS-Sequenz(Einbuchstabencode): INADL+01-YIDIERPSTGGLGFSVVALR...
open (PDZ,'<','c:\users\thomas\documents\pdzdb.txt') or print "Database not found. Please ensure correct path\n" and die $!;
@pdzdb = <PDZ>; 

#___________________________________________________________________________________________________________________________________________________________________

#Unterteilung des Arrays mit allen PDZs in einzelne Arrays 
$pdzdblaenge = $#pdzdb + 1;
@pdzdbname = @pdzdb;
@pdzdbseq = @pdzdb;

$pdznamecut = 0;
$pdzdbname = @pdzdbname;
$pdzdbseq = @pdzdbseq;

foreach ($i = 0; $i < $pdzdbname; ++$i) {
$pdznamecut = $pdzdbname[ $i ];
@split = 0;
@split = split('-', $pdznamecut);
    for ( $h = 0; $h < 2; ++$h ) {
        $g = $h+1;
    #print "$g\t $split[$h]\n";
    $pdzdbname[$i] = $split[0];
    $pdzdbseq[$i] = $split[1];
    }
}


#_______________________________________________________________________________________________________________________________________________________________

#Array im Array:; $asposition ist der Indexwert der die AS-Anzahl pro PDZ beschreibt
#@pdzseqs ist das Array der Arrays; Die PDZ-Sammlung
#$pdzdbindex ist die jeweilige PDZ in der PDZ-Sammlung

@pdzseqs;
$aslaenge;
$pdzdbindex;
$asposition;
@pdzhelixwerte;
@pdzsheetwerte;

#AS-Counter ist immer einer höher als Position im Array! Wichtig für spätere Zuornung!
$ascounter;

#Zur Definition des Startpunkts um die Helix zu suchen:
@helixalgostartwerte;
$aslaengedrittel;

#Zur Definition des Faltblatt-Bindungsabschnitts
@sheetalgoendwerte;
$aslaengeviertel;

for $pdzdbindex ( 0..$pdzdblaenge-1 ) {
  $hilfsskalarlaenge = $pdzdbseq[$pdzdbindex];
    $aslaenge = length($hilfsskalarlaenge);

    #Statt Unterteilung der Arrays in Drittel, definieren eines Arrays von Startwerten für den Suchalgorithmus, mit Rundungsfunktion sprintf
    #Unterteilung der Arrays in Viertel zur Suche des Endpunkts des ersten Sequenzabschnittes (Bindung nur im ersten 3/16 der Sequenz)
    $aslaengedrittel = $aslaenge * (2/3);
    $aslaengeviertel = $aslaenge * (3/16);
$aslaengedrittel = sprintf "%.0f", $aslaengedrittel;
$aslaengeviertel = sprintf "%.0f", $aslaengeviertel;
$helixalgostartwerte[$pdzdbindex] = $aslaengedrittel;
$sheetalgoendwerte[$pdzdbindex] = $aslaengeviertel;


    $asposition = 0;
       for ($asposition=0; $asposition<$aslaenge;) {
    $pdzseqs[$pdzdbindex][$asposition] = substr($hilfsskalarlaenge,$asposition,1,);

    #hier Zuordnung der Helixwerte und Sheetwerte in innerer Schleife
    $hilfsskalar = $pdzseqs[$pdzdbindex][$asposition];
    $hilfshelix = $helixwahrscheinlichkeiten{$hilfsskalar};
    $hilfssheet = $faltblattwahrscheinlichkeiten{$hilfsskalar};
    $hilfsloop = $loopwahrscheinlichkeiten{$hilfsskalar};
    $pdzsheetwerte[$pdzdbindex][$asposition] = $hilfssheet;
    $pdzhelixwerte[$pdzdbindex][$asposition] = $hilfshelix;
    $pdzloopwerte[$pdzdbindex][$asposition] = $hilfsloop;
    $ascounter = $asposition+1; 
    #print "$pdzdbname[$pdzdbindex]\t\t", "$pdzseqs[$pdzdbindex][$asposition]\t\t" ,"$pdzhelixwerte[$pdzdbindex][$asposition]\t\t", "$ascounter\t\t", "$helixalgostartwerte[$pdzdbindex]\n";
    $asposition++;
    }
$pdzdbindex++;

}
#__________________________________________________________________________________________________________________________________

#ZO1,PDZ1,2H3M;Pals1,PDZ1,4UU5;PATJ,PDZ6,2EHR;MUPP1,PDZ11,2QG1;Lin7b,PDZ1,2DKR;DLGHomolog2,PDZ2,2BYG;PDLim2,PDZ1,2PA1;IKEPP,PDZ3,2V90
#Alle Helices haben Längen von 11-12 Aminosäuren (wahrscheinlich je nach Experimentator); Alle Sequenzen erlauben, die Struktur zu dritteln und nur das letzte Drittel auf die Helix zu untersuchen
#Suchalgorithmus für die Helix im letzten Drittel der PDZ-Domänen

$helixcluster1;
$helixcluster2;
$helixposition1;
$helixposition1;
$helixclustercounter;
$inkrement;
$i;
$j;
$pdzdbindex;
$zaehlerinkrementhelix;
$zaehlerinkrementsheet;

@pdzsheetmaxima;
@pdzhelixmaxima;

#1. Schleife klappert die PDZ-Domänen ab: Herausfinden der Clusterpositionen
for $pdzdbindex(0..$pdzdblaenge-1){
$inkrement = 0;


$hilfsskalarlaenge = $pdzdbseq[$pdzdbindex];
$aslaenge = length($hilfsskalarlaenge);

#Hier Ermittlung des Zählers, um die jeweilige PDZ komplett durchzurastern: Gesamtlänge -2/3 - 10 (Definiert max. von 11 AS Länge des Clusters) -8 (empirischer Wert als konservativer Minimalabstand zwischen Helix und C-Terminus)
$helixsuchbereich = $aslaenge -18;

$sheetsuchbereich = $sheetalgoendwerte[$pdzdbindex];

#__________________________________________________________________________________________________________________________________________________________

#Dieser Block in der Schleife behandelt das B-Sheet. Der Block darunter (Baugleich, aber in der gleichen übergeordeten for-Schleife) behandelt nur die Helix

#Zweite Schleife, die den Suchbereich des Sheets abklappern soll (fängt bei 4 an, da die ersten 5 AS (#0-5) nie im Bereich der Tasche sind)
for $zaehlerinkrementsheet (4..$sheetalgoendwerte[$pdzdbindex]) {
$inkrement = 0;

#Dritte Schleife ermittelt den Clusterwert des Sheets an der ersten Position (Max 5 AS lang, darum 4 als Grenze)
for $j (0..4) {
$i = $zaehlerinkrementsheet + $j;
$inkrement = $inkrement + $pdzsheetwerte[$pdzdbindex][$i];

$j++;
}

#Baustelle: Zusatzbedingungen Prolin und Glycylglycin einbauen um Genauigkeit zu erhöhen
#if/else-Struktur zum Bestimmen des Maximalen Sheetscores; Erste ifstruktur macht den Start, else(if)Struktur gleicht ab und füllt das Array @pdzsheetmaxima
if ($zaehlerinkrementsheet == 4) {
    $sheetcluster1 = $inkrement;
    $pdzsheetmaxima[$pdzdbindex] = $zaehlerinkrementsheet; 
}
else {$sheetcluster2 = $inkrement;
   
    if ($sheetcluster1 < $sheetcluster2) {
    $sheetcluster1 = $sheetcluster2;
    $pdzsheetmaxima[$pdzdbindex] = $zaehlerinkrementsheet; 
    }
}
$sheetende = $pdzsheetmaxima[$pdzdbindex] + 4;
#print "die PDZ ist $pdzdbname[$pdzdbindex]\t","das Sheet geht von $pdzsheetmaxima[$pdzdbindex] bis $sheetende\n";

$zaehlerinkrementsheet++;
}
#_______________________________________________________________________________________________________________________________________________________________

#Dieser Block in der Schleife behandelt die Helix. Der Block darüber (Baugleich, aber in der gleichen übergeordeten for-Schleife) behandelt nur das Sheet

#Zweite Schleife, die den Suchbereich der Helix abklappern soll
for $zaehlerinkrementhelix ($helixalgostartwerte[$pdzdbindex]..$helixsuchbereich) {
$inkrement = 0;

#Dritte Schleife ermittelt den Clusterwert an der ersten Position
for $j (0..10) {
$i = $zaehlerinkrementhelix + $j;
$inkrement = $inkrement + $pdzhelixwerte[$pdzdbindex][$i];

$j++;
}

#if/else-Struktur zum Bestimmen des Maximalen Helixscores; Erste ifstruktur macht den Start, else(if)Struktur gleicht ab und füllt das Array @pdzhelixmaxima
if ($zaehlerinkrementhelix < $helixalgostartwerte[$pdzdbindex]) {
    $helixcluster1 = $inkrement;
    $pdzhelixmaxima[$pdzdbindex] = $zaehlerinkrementhelix; 
}
else {$helixcluster2 = $inkrement;
   
    if ($helixcluster1 < $helixcluster2) {
    $helixcluster1 = $helixcluster2;
    $pdzhelixmaxima[$pdzdbindex] = $zaehlerinkrementhelix; 
    }
}

#print "die PDZ ist $pdzdbname[$pdzdbindex]\t";
$zaehleroben = $zaehlerinkrement + 10;
#print "Der kumulierte Helixscore des Clusters von der AS# $zaehlerinkrement bis zur AS# $zaehleroben ist $inkrement. Cluster max an aktueller Position: $helixcluster1\n";
$zaehlerinkrementsheet++;
$zaehlerinkrementhelix++;
}

$helixcluster1 = 0;
$helixcluster2 = 0;

$pdzdbindex++;
}
#_______________________________________________________________________________________________________________________________________________________________

#Erstellung dreier Arrays mit Helixsequenzen in Abhängigkeit der PDZ-Domänen, in drei Rastern (wahrscheinlichste Helix-1, wahrscheinlichste Helix, wahrscheinlichste Helix+1)
#Beim Abgleich mit 5 Proteinstrukturen hat die Sequenz der wahrscheinlichsten Helix immer mit einer Abweichung von max. 2 AS gepasst

$pdzdbindex = 0;
$zaehleroben = 0;
$zaehlerunten;
@helixsequenz;
@helixsequenzminus1;
$zaehleruntenminus1;
@helixsequenzminus2;
$zaehleruntenminus2;
@$helixsequenzplus1;
$zaehleruntenplus1;
@$helixsequenzplus2;
$zaehleruntenplus2;
$zaehlerhelixsequenz;
@hilfsarray;
@hilfsarrayminus1;
@hilfsarrayplus1;
@hilfsarrayminus2;
@hilfsarrayplus2;

#Helixmaxima (Länge 10, davon jedoch links und rechts eine abgezogen (+1 und (10-1=+9)), bei Bestimmung der oberen und unteren Zähler, da äußere AS bei Bindung keine Rolle spielen
for $pdzdbindex ( 0..$pdzdblaenge-1 ){
$zaehlerunten = $pdzhelixmaxima[$pdzdbindex]+1;
$zaehleroben = $pdzhelixmaxima[$pdzdbindex] + 9;
print "Predicted Helix of PDZs binding area $pdzdbname[$pdzdbindex] spans from AA #$pdzhelixmaxima[$pdzdbindex] to AA #$zaehleroben\n";

$zaehlerhelixsequenz = 0;
    for ($zaehlerunten..$zaehleroben){

        $helixsequenz[$pdzdbindex][$zaehlerhelixsequenz] = $pdzseqs[$pdzdbindex][$zaehlerunten];
        $zaehleruntenminus1 = $zaehlerunten-1;
        $helixsequenzminus1[$pdzdbindex][$zaehlerhelixsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenminus1];
        $zaehleruntenminus2 = $zaehlerunten-2;
        $helixsequenzminus2[$pdzdbindex][$zaehlerhelixsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenminus2];
        $zaehleruntenplus1 = $zaehlerunten +1;
        $helixsequenzplus2[$pdzdbindex][$zaehlerhelixsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenplus2];
        $zaehleruntenplus2 = $zaehlerunten +2;
        $helixsequenzplus1[$pdzdbindex][$zaehlerhelixsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenplus2];
        $zaehlerunten++;
        @hilfsarray[$zaehlerhelixsequenz] = $helixsequenz[$pdzdbindex][$zaehlerhelixsequenz];
        @hilfsarrayminus1[$zaehlerhelixsequenz] = $helixsequenzminus1[$pdzdbindex][$zaehlerhelixsequenz];
        @hilfsarrayplus1[$zaehlerhelixsequenz] = $helixsequenzplus1[$pdzdbindex][$zaehlerhelixsequenz];
        @hilfsarrayminus2[$zaehlerhelixsequenz] = $helixsequenzminus2[$pdzdbindex][$zaehlerhelixsequenz];
        @hilfsarrayplus2[$zaehlerhelixsequenz] = $helixsequenzplus2[$pdzdbindex][$zaehlerhelixsequenz];
        $zaehlerhelixsequenz++;
    }
#Abrufen einer Sequenz in Abhängigkeit des pdzdbindex und des zugeordenten Helixmaximums

print "Predicted Helix of PDZ, possibility #1 $pdzdbname[$pdzdbindex] has the sequence @hilfsarrayminus2\n";
print "Predicted Helix of PDZ, possibility #2 $pdzdbname[$pdzdbindex] has the sequence  @hilfsarrayminus1\n";
print "Predicted Helix of PDZ, possibility #3 $pdzdbname[$pdzdbindex] has the sequence   @hilfsarray\n";
print "Predicted Helix of PDZ, possibility #4 $pdzdbname[$pdzdbindex] has the sequence     @hilfsarrayplus1\n";
print "Predicted Helix of PDZ, possibility #5 $pdzdbname[$pdzdbindex] has the sequence      @hilfsarrayplus2\n\n";
$pdzdbindex++; 
}

#_______________________________________________________________________________________________________________________________________________________________


#Erstellung dreier Arrays mit Helixsequenzen in Abhängigkeit der PDZ-Domänen, in drei Rastern (wahrscheinlichste Helix-1, wahrscheinlichste Helix, wahrscheinlichste Helix+1)
#Beim Abgleich mit 5 Proteinstrukturen hat die Sequenz der wahrscheinlichsten Helix immer mit einer Abweichung von max. 2 AS gepasst

$pdzdbindex = 0;
$zaehleroben = 0;
$zaehlerunten = 0;
@sheetsequenz;
@sheetsequenzminus1;
$zaehleruntenminus1 = 0;
@sheetsequenzminus2;
$zaehleruntenminus2 = 0;
@sheetsequenzplus1;
$zaehleruntenplus1 = 0;
@sheetsequenzplus2;
$zaehleruntenplus2 = 0;
$zaehlersheetsequenz;
@hilfsarraysheet;
@hilfsarrayminus1sheet;
@hilfsarrayplus1sheet;
@hilfsarrayminus2sheet;
@hilfsarrayplus2sheet;

for $pdzdbindex ( 0..$pdzdblaenge-1 ){
$zaehlerunten = $pdzsheetmaxima[$pdzdbindex] -2;
$zaehleroben = $pdzsheetmaxima[$pdzdbindex] + 6;
print "Predicted Loop + Sheet of PDZs binding area $pdzdbname[$pdzdbindex] spans from AA #$zaehlerunten to AA #$zaehleroben\n";

$zaehlersheetsequenz = 0;
    for ($zaehlerunten..$zaehleroben){

        $sheetsequenz[$pdzdbindex][$zaehlersheetsequenz] = $pdzseqs[$pdzdbindex][$zaehlerunten];

        $zaehleruntenminus1 = $zaehlerunten-1;
        $sheetsequenzminus1[$pdzdbindex][$zaehlersheetsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenminus1];
        $zaehleruntenminus2 = $zaehlerunten-2;
        $sheetsequenzminus2[$pdzdbindex][$zaehlersheetsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenminus2];
        $zaehleruntenplus1 = $zaehlerunten +1;
        $sheetsequenzplus1[$pdzdbindex][$zaehlersheetsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenplus1];
        $zaehleruntenplus2 = $zaehlerunten +1;
        $sheetsequenzplus2[$pdzdbindex][$zaehlersheetsequenz] = $pdzseqs[$pdzdbindex][$zaehleruntenplus2];
        $zaehlerunten++;
        @hilfsarraysheet[$zaehlersheetsequenz] = $sheetsequenz[$pdzdbindex][$zaehlersheetsequenz];
        @hilfsarrayminus1sheet[$zaehlersheetsequenz] = $sheetsequenzminus1[$pdzdbindex][$zaehlersheetsequenz];
        @hilfsarrayminus2sheet[$zaehlersheetsequenz] = $sheetsequenzminus2[$pdzdbindex][$zaehlersheetsequenz];
        @hilfsarrayplus1sheet[$zaehlersheetsequenz] = $sheetsequenzplus1[$pdzdbindex][$zaehlersheetsequenz];
        @hilfsarrayplus2sheet[$zaehlersheetsequenz] = $sheetsequenzplus2[$pdzdbindex][$zaehlersheetsequenz];
        $zaehlersheetsequenz++;
    }
#Abrufen einer Sequenz in Abhängigkeit des pdzdbindex und des zugeordenten Helixmaximums

print "Predicted Loop + Sheet of PDZ, possibility #1 $pdzdbname[$pdzdbindex] has the sequence @hilfsarrayminus2sheet\n";
print "Predicted Loop + Sheet of PDZ, possibility #2 $pdzdbname[$pdzdbindex] has the sequence   @hilfsarrayminus1sheet\n";
print "Predicted Loop + Sheet of PDZ, possibility #3 $pdzdbname[$pdzdbindex] has the sequence     @hilfsarraysheet\n";
print "Predicted Loop + Sheet of PDZ, possibility #4 $pdzdbname[$pdzdbindex] has the sequence       @hilfsarrayplus1sheet\n";
print "Predicted Loop + Sheet of PDZ, possibility #5 $pdzdbname[$pdzdbindex] has the sequence        @hilfsarrayplus2sheet\n\n";
$pdzdbindex++; 
}


#_______________________________________________________________________________________________________________________________________________________________
$i = 0;
print "\n_____________________________________________________________________________________________________________________________________\n\n";
print "Welcome to \n\n";
print "C ollating\nO ligomeric\nM olecules of\nP DZdomains via\nA lignment\nR anked by\nE volutionary\nS imilarities\n\n\n";
while ($i < $pdzdblaenge) {
$i++;
$vergleich = $vergleich +($i-1);
}
$i = 0;
print "The database contains $pdzdblaenge entries.\n"; 
print "Currently, the calculation of $vergleich unique similarity scores is possible.\n"; 
#do {
print "_____________________________________________________________________________________________________________________________________\n";
#_______________________________________________________________________________________________________________________________________________________________
$suchindex = 0;
$suchindexarray = XXX; #Darf nicht als 0 definiert werden

#Teilstück zum Identifizieren der PDZ of interest

print "The PDZ domains enlisted in the database are \n\n @pdzdbname\n\n\n";
print "calculating, please wait...\n";
#print "Please enter a PDZ domain of interest (Format: PROTEIN_PDZ#XX, e.g. -->INADL_01<--) or enter exit\n";
#$suchparameter = <STDIN>;
#print "\n_____________________________________________________________________________________________________________________________________\n\n";
#chomp $suchparameter;
#$suchparameter = uc $suchparameter;
$pdzdbvergleich;

#Suchparameter ersetzen mit Schleife, die pdzdb abklappert (Für Position 1, exerzier alles durch.Printe alles, dann switch zu position 2 usw.) Riesenschleife außenrum einfach mit Reset der Parameter sollte funktionieren.
#Parameter BLOSUM1 ersetzen durch äußere Schleife

#Wenn das alles läuft, Darstellung optimieren! Sort-Funktion rausschmeißen und tabellarische Übersicht machen. 
#1. Print Platzhalter. Print pdzbdarray. print \n. (das alles außerhalb der SChleife?)
#Print PDZ der äußeren Schleife, print dann Ergebnis nach namen sortiert.  



#suchindex klapper das pdz array ab und definiert $pdzdbvergleich als jeweilige Position
#pdzdbvergleich wird dann mit der eingabe verglichen und, falls positiv, wird $suchindex als nummer der pdz im array definiert.
for $suchindex (0..$pdzdblaenge-1 ) {
  $pdzdbvergleich = $pdzdbname[$suchindex];


  if ($pdzdbvergleich eq $suchparameter){
    $suchindexarray = $suchindex;
  
  }
  $suchindex++;

}

#hier wird der suchindex benutzt um die jeweilige sheetsequenz und helixsequenz rauszusuchen
if ($suchindexarray ne XXX) {
#print "$pdzdbname[$suchindexarray] \t";

for $printindexsheet (0..8){
  @hasheetprint[$printindexsheet] = $sheetsequenz[$suchindexarray][$printindexsheet];
$printindexsheet++;
 }
for $printindexhelix (0..8){
  @hahelixprint[$printindexhelix] = $helixsequenz[$suchindexarray][$printindexhelix];
$printindexhelix++;
 }

 # print "You have chosen $pdzdbname[$suchindexarray] with the calculated beta sheet binding sequence \n @hasheetprint \n and the calculated helix sequence \n @hahelixprint\n in the binding area\n";
}
#elsif ($suchparameter eq "exit"){
 # print "Program aborted by user";
 # die;}
#else { 
#  print"____________________________________________________________________________________\n";
 # print "Error: PDZ not found\n";
 # print "The available PDZ domains are \n\n @pdzdbname\n\n\n";
  #print "Please restart the program and use one of the PDZ domains listed above\n";
#die;} 

#_______________________________________________________________________________________________________________________________________________________________


#blosum1 und 2 mit Variablen aus Array füttern, und diese in neues Array übersezten
$blosum1;
$blosum2;
chomp $blosum1;
chomp $blosum2;
#Reihenfolge: A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V

for $index1 (0..$pdzdblaenge-1){
#Ende der Schleife in Zeile 714

#SUBANFANGframe1 vs frame 1______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus2[$index1][$asposi];
    $blosum2 = $helixsequenzminus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus2[$index1][$asposi];
    $blosum2 = $sheetsequenzminus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix1[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet1[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 1 vs frame2______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus2[$index1][$asposi];
    $blosum2 = $helixsequenzminus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus2[$index1][$asposi];
    $blosum2 = $sheetsequenzminus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix2[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet2[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 1 vs frame3______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus2[$index1][$asposi];
    $blosum2 = $helixsequenz[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus2[$index1][$asposi];
    $blosum2 = $sheetsequenz[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix3[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet3[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 1 vs frame4______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus2[$index1][$asposi];
    $blosum2 = $helixsequenzplus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus2[$index1][$asposi];
    $blosum2 = $sheetsequenzplus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix4[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet4[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 1 vs frame5______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus2[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus2[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix5[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet5[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 2 vs 2_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzminus1[$index1][$asposi];
    $blosum2 = $helixsequenzminus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus1[$index1][$asposi];
    $blosum2 = $sheetsequenzminus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix6[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet6[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster

}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix2[$pdzdbindex]\t $arrayblosumwertesheet2[$pdzdbindex]\t $arraymerge2[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 2 vs 3_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzminus1[$index1][$asposi];
    $blosum2 = $helixsequenz[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus1[$index1][$asposi];
    $blosum2 = $sheetsequenz[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix7[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet7[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster

}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix2[$pdzdbindex]\t $arrayblosumwertesheet2[$pdzdbindex]\t $arraymerge2[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 2 vs 4_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzminus1[$index1][$asposi];
    $blosum2 = $helixsequenzplus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus1[$index1][$asposi];
    $blosum2 = $sheetsequenzplus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix8[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet8[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster

}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix2[$pdzdbindex]\t $arrayblosumwertesheet2[$pdzdbindex]\t $arraymerge2[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe 2 vs 5_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzminus1[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus1[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix9[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet9[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster

}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix2[$pdzdbindex]\t $arrayblosumwertesheet2[$pdzdbindex]\t $arraymerge2[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe3 vs 3_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenz[$index1][$asposi];
    $blosum2 = $helixsequenz[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenz[$index1][$asposi];
    $blosum2 = $sheetsequenz[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix10[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet10[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe3 vs 4_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenz[$index1][$asposi];
    $blosum2 = $helixsequenzplus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenz[$index1][$asposi];
    $blosum2 = $sheetsequenzplus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix11[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet11[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe3 vs 5_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenz[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenz[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix12[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet12[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs 4_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenzplus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenzplus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix13[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet13[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs 5_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix14[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet14[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe5 vs 5_______________________________________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;


for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    $blosum1 = $helixsequenzplus2[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus2[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix15[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet15[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix3[$pdzdbindex]\t $arrayblosumwertesheet3[$pdzdbindex]\t $arraymerge3[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe2 vs frame 1 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzminus1[$index1][$asposi];
    $blosum2 = $helixsequenzminus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzminus1[$index1][$asposi];
    $blosum2 = $sheetsequenzminus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix16[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet16[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________
#SUBANFANGframe3 vs frame 1 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenz[$index1][$asposi];
    $blosum2 = $helixsequenzminus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenz[$index1][$asposi];
    $blosum2 = $sheetsequenzminus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix17[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet17[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs frame 1 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenzminus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenzminus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix18[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet18[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe5 vs frame 1 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus2[$index1][$asposi];
    $blosum2 = $helixsequenzminus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus2[$index1][$asposi];
    $blosum2 = $sheetsequenzminus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix19[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet19[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe3 vs frame 2 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenz[$index1][$asposi];
    $blosum2 = $helixsequenzminus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenz[$index1][$asposi];
    $blosum2 = $sheetsequenzminus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix20[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet20[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs frame 2 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenzminus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenzminus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix21[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet21[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe5 vs frame 2 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus2[$index1][$asposi];
    $blosum2 = $helixsequenzminus1[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus2[$index1][$asposi];
    $blosum2 = $sheetsequenzminus1[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix22[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet22[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs frame 3 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenz[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenz[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix23[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet23[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe5 vs frame 3 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus2[$index1][$asposi];
    $blosum2 = $helixsequenz[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus2[$index1][$asposi];
    $blosum2 = $sheetsequenz[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix24[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet24[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#SUBANFANGframe4 vs frame 5 (Backwards-Ergänzungen)_______________________________________________________________________________________________________________________________
$blosumzuordnung = Z;
$pdzdbindex = 0;
$inkrementhelix =0;
$inkrementsheet =0;

for $pdzdbindex (0..$pdzdblaenge-1) {
$asposi = 0;
for $asposi(0..8) {

$posicounter = 0;
$helixodersheet = 0;
#Hier wird beides einmal für den Helixbereich und einmal für den Sheetbereich durchlaufen
#In jeder Option sind nochmals drei Optionen mit separatem Counter verbaut für die Möglichkeiten zum Vergleich (Rasterungen)

  for $helixodersheet (0..1) {
  
  if ($helixodersheet == 0) {
    #kann blosum1 einfach durch eine innere schleife ersetzt werden? die an jede position gebracht wird?
    $blosum1 = $helixsequenzplus1[$index1][$asposi];
    $blosum2 = $helixsequenzplus2[$pdzdbindex][$asposi];
  }

  elsif ($helixodersheet == 1){
    $blosum1 = $sheetsequenzplus1[$index1][$asposi];
    $blosum2 = $sheetsequenzplus2[$pdzdbindex][$asposi];
  }

&blosum80schleife;

if ($helixodersheet == 0) {$inkrementhelix = $inkrementhelix + $blosumzuordnung;}
if ($helixodersheet == 1) {$inkrementsheet = $inkrementsheet + $blosumzuordnung;}

$asposi++;
$helixodersheet++;
  }


$arrayblosumwertehelix25[$index1][$pdzdbindex] = $inkrementhelix; #Hier nochmal inkrementhelix zugewiesen
$arrayblosumwertesheet25[$index1][$pdzdbindex] = $inkrementsheet; #Hier nochmal inkrementsheet zugewiesen statt posicluster
}

#print "$pdzdbindex\t $inkrement\n";
$inkrementhelix = 0;
$inkrementsheet = 0;

$zaehlerindex = $pdzdbindex+1;
#print "$zaehlerindex\t $pdzdbname[$pdzdbindex]\t\t $arrayblosumwertehelix1[$pdzdbindex]\t $arrayblosumwertesheet1[$pdzdbindex]\t $arraymerge1[$pdzdbindex]\n";

$pdzdbindex++;
}
#SUBENDE_______________________________

#Ende, Start Z487
$index1++;}


#Ergänzung zu dem Block und dem der Helixlängen: Maxarray für Sequenzen definieren und mit jeweiligen Sequenzen füttern, je nachdem welche die Max-Bedingung ist!!!
#$helixsequenz[X][Y]
#$helixsequenzminus1[X][Y]
#$helixsequenzplus1[X][Y]
#$sheetsequenz[X][Y]
#$sheetsequenzminus1[X][Y]
#$sheetsequenzplus1[X][Y]
@helixsequenzbest;
@sheetsequenzbest;

#------------------------------------------------------------------------------------
$pdzdbindex = 0;
$index1 = 0;

for $index1 (0..$pdzdblaenge-1) {

#Hier Vergleich der drei  mal zwei!!! Arrays und mergen in das größte Array. Arraymerge überall rausnehmen und zentralisieren.
for $pdzdbindex (0..$pdzdblaenge-1) {
    

#Max Array wird mit erstem Wert gefüllt
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix1[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$pdzdbindex][$c] = $helixsequenzminus1[$pdzdbindex][$c];
   $c++;} $c = 0;


#Max Array wird nach und nach abgeglichen
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix2[$index1][$pdzdbindex] ){
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix2[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
} 
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix3[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix3[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix4[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix4[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix5[$index1][$pdzdbindex] ){
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix5[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
} 
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix6[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix6[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix7[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix7[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix8[$index1][$pdzdbindex] ){
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix8[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
} 
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix9[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix9[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix10[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix10[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix11[$index1][$pdzdbindex] ){
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix11[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
} 
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix12[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix12[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix13[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix13[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix14[$index1][$pdzdbindex] ){
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix14[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
} 
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix15[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix15[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;



}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix16[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix16[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix17[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix17[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix18[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix18[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix19[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix19[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix20[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix20[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix21[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix21[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix22[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix22[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix23[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix23[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix24[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix24[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertehelixmax[$index1][$pdzdbindex] < $arrayblosumwertehelix25[$index1][$pdzdbindex]) {
    $arrayblosumwertehelixmax[$index1][$pdzdbindex] = $arrayblosumwertehelix25[$index1][$pdzdbindex];
foreach $c (0..8){
    $helixsequenzbest[$index1][$pdzdbindex][$c] = $helixsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}

 # print "$pdzdbname[$index1] vs ";
  #print "$pdzdbname[$pdzdbindex]";
  #print "$arrayblosumwertehelix1[$index1][$pdzdbindex], $arrayblosumwertehelix2[$index1][$pdzdbindex], $arrayblosumwertehelix3[$index1][$pdzdbindex], $arrayblosumwertehelix4[$index1][$pdzdbindex], $arrayblosumwertehelix5[$index1][$pdzdbindex] ,$arrayblosumwertehelix6[$index1][$pdzdbindex],$arrayblosumwertehelix7[$index1][$pdzdbindex],$arrayblosumwertehelix8[$index1][$pdzdbindex],$arrayblosumwertehelix9[$index1][$pdzdbindex],$arrayblosumwertehelix10[$index1][$pdzdbindex],$arrayblosumwertehelix11[$index1][$pdzdbindex],$arrayblosumwertehelix12[$index1][$pdzdbindex],$arrayblosumwertehelix13[$index1][$pdzdbindex],$arrayblosumwertehelix14[$index1][$pdzdbindex],$arrayblosumwertehelix15[$index1][$pdzdbindex]\n";




#helixvergleiche in der For-schleife oben
$arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet1[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenzminus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;

if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet2[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet2[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet3[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet3[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet4[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet4[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet5[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet5[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet6[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet6[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet7[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet7[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet8[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet8[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet9[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet9[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet10[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet10[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet11[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet11[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet12[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet12[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet13[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet13[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet14[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet14[$index1][$pdzdbindex];
foreach $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c] = $sheetsequenz[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet15[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet15[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet16[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet16[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet17[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet17[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet18[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet18[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet19[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet19[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet20[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet20[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet21[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet21[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet22[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet22[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet23[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet23[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet24[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet24[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}
if ($arrayblosumwertesheetmax[$index1][$pdzdbindex] < $arrayblosumwertesheet25[$index1][$pdzdbindex]) {
    $arrayblosumwertesheetmax[$index1][$pdzdbindex] = $arrayblosumwertesheet25[$index1][$pdzdbindex];
    for $c (0..8){
     $sheetsequenzbest[$index1][$pdzdbindex][$c]= $sheetsequenzplus1[$index1][$pdzdbindex][$c];
   $c++;} $c = 0;
}

$arraymergemax[$index1][$pdzdbindex] = $arrayblosumwertesheetmax[$index1][$pdzdbindex] + $arrayblosumwertehelixmax[$index1][$pdzdbindex];
#print "$sheetsequenzbest[$pdzdbindex][0..8]\n";
#print "\n\n";
#print "$helixsequenzbest[$pdzdbindex][0..8]\n";
#print "$index1\n";
#print "$pdzdbindex\n";

$pdzdbindex++;
}
$index1++;}
#______________________________________________________________________________________________________________________________________________________________

#im folgenden drei Abschnitten werden in 3 Modulen die jeweiligen Dateien mit den Scores erstellt (Maximalscores, Sheetscores und Helixscores, jeweils eine Matrix)
$time = localtime ;
#____________________________________________________________________
open (FH, ">COMPARES_maxscores.xls") or die ("COMPARES_maxscores.xls");

#Header
print FH "$time\n";
print FH "___________________________________________________________________________________________\n";
print FH "This document has been created with\n";
print FH "C ollating\nO ligomeric\nM olecules of\nP DZdomains via\nA lignment\nR anked by\nE volutionary\nS imilarities\n\n\n";
print FH "COMPARESv2.3.pl\n";
print FH "The connected database contains $pdzdblaenge entries.\n"; 
print FH "Currently, the calculation of $vergleich unique similarity scores is possible.\n"; 
print FH "Total scores\n";
print FH "________________________________________________________________________________________\n";
#Header ende

$pdzdbindex = 0;
$index1 = 0;

#erstes Modul printet die oberste Reihe
print FH "\t"; #für die Leerstelle in der ersten Zelle der Matrix
for $index1 (0..$pdzdblaenge-1) {
 print FH "$pdzdbname[$index1]\t";

$index1++;}


$index1 = 0;


for $index1 (0..$pdzdblaenge-1) {
  $pdzdbindex = 0;
   print FH "\n";
    print FH "$pdzdbname[$index1]\t";

  #Korrigiert Längenproblem mit zu kurzen Strings, die sonst beim Ausdrucken im Raster verschieben
        $laengenkorrektur = length ($pdzdbname[$pdzdbindex]);
        if ($laengenkorrektur < 8) {print FH "   ";}
       
     print "\t";

  for $pdzdbindex (0..$pdzdblaenge-1) {



  print FH "$arraymergemax[$index1][$pdzdbindex]\t";
  $pdzdbindex++;}


$index1++;}

close FH;
#_______________________________________________________________________________________________________________________________________________________________
open (FH, ">COMPARES_sheetcores.xls") or die ("COMPARES_sheetscores.xls");

#Header
print FH "$time\n";
print FH "___________________________________________________________________________________________\n";
print FH "This document has been created with\n";
print FH "C ollating\nO ligomeric\nM olecules of\nP DZdomains via\nA lignment\nR anked by\nE volutionary\nS imilarities\n\n\n";
print FH "COMPARESv2.3.pl\n";
print FH "The connected database contains $pdzdblaenge entries.\n"; 
print FH "Currently, the calculation of $vergleich unique similarity scores is possible.\n"; 
print FH "Sheet scores\n";
print FH "________________________________________________________________________________________\n";
#Header ende

$pdzdbindex = 0;
$index1 = 0;

#erstes Modul printet die oberste Reihe
print FH "\t"; #für die Leerstelle in der ersten Zelle der Matrix
for $index1 (0..$pdzdblaenge-1) {
 print FH "$pdzdbname[$index1]\t";

$index1++;}


$index1 = 0;


for $index1 (0..$pdzdblaenge-1) {
  $pdzdbindex = 0;
   print FH "\n";
    print FH "$pdzdbname[$index1]\t";

  #Korrigiert Längenproblem mit zu kurzen Strings, die sonst beim Ausdrucken im Raster verschieben
        $laengenkorrektur = length ($pdzdbname[$pdzdbindex]);
        if ($laengenkorrektur < 8) {print FH "   ";}
       
     print "\t";

  for $pdzdbindex (0..$pdzdblaenge-1) {



  print FH "$arrayblosumwertesheetmax[$index1][$pdzdbindex]\t";
  $pdzdbindex++;}


$index1++;}

close FH;
#_______________________________________________________________________________________________________________________________________________________________
open (FH, ">COMPARES_helixscores.xls") or die ("COMPARES_helixscores.xls");

#Header
print FH "$time\n";
print FH "___________________________________________________________________________________________\n";
print FH "This document has been created with\n";
print FH "C ollating\nO ligomeric\nM olecules of\nP DZdomains via\nA lignment\nR anked by\nE volutionary\nS imilarities\n\n\n";
print FH "COMPARESv2.3.pl\n";
print FH "The connected database contains $pdzdblaenge entries.\n"; 
print FH "Currently, the calculation of $vergleich unique similarity scores is possible.\n"; 
print FH "Helix scores\n";
print FH "________________________________________________________________________________________\n";
#Header ende

$pdzdbindex = 0;
$index1 = 0;

#erstes Modul printet die oberste Reihe
print FH "\t"; #für die Leerstelle in der ersten Zelle der Matrix
for $index1 (0..$pdzdblaenge-1) {
 print FH "$pdzdbname[$index1]\t";

$index1++;}

$index1 = 0;

for $index1 (0..$pdzdblaenge-1) {
  $pdzdbindex = 0;
   print FH "\n";
    print FH "$pdzdbname[$index1]\t";

  #Korrigiert Längenproblem mit zu kurzen Strings, die sonst beim Ausdrucken im Raster verschieben
        $laengenkorrektur = length ($pdzdbname[$pdzdbindex]);
        if ($laengenkorrektur < 8) {print FH "   ";}
       
     print "\t";

  for $pdzdbindex (0..$pdzdblaenge-1) {

  print FH "$arrayblosumwertehelixmax[$index1][$pdzdbindex]\t";
  $pdzdbindex++;}

$index1++;}

close FH;
#_______________________________________________________________________________________________________________________________________________________________


#Abschnitt zur Sortierung des Arrays nach total Scores. Problem: Inkrement wird nicht richtig gezählt (Wenn man drucken möchte überspringt es Zahlen (nur kosmetischer Fehler))
#print "\n_____________________________________________________________________________________________________________________________________\n\n";
#print "\n \t PDZ Name \t Helix Score \t\t Helix Sequence \t Sheet Score \t Sheet Sequence \t Total Score \n";
#print "_____________________________________________________________________________________________________________________________________\n";
@arraysortmax4;
@arraysortmax4 = sort { $a <=> $b } @arraymergemax;
@arraysortmax4 = reverse @arraysortmax4;
@pdzdbname4 = @pdzdbname;
$c = 0;
$j = 0;
$i = 0;


for $j (0..$pdzdblaenge-1){;
  $i = 0;
  for $i (0..$pdzdblaenge-1){
    $compare1 = $arraymergemax[$i];
    $compare2 = $arraysortmax4[$j];
      if ($compare1 eq $compare2) {
        #print "\t $pdzdbname4[$i]"; 

        #Korrigiert Längenproblem mit zu kurzen Strings, die sonst beim Ausdrucken im Raster verschieben
        $laengenkorrektur = length ($pdzdbname4[$i]);
        if ($laengenkorrektur < 8) {print "   ";}

       # print "\t\t $arrayblosumwertehelixmax[$i]\t \t";
        foreach $c (0..8) { 
            #print "$helixsequenzbest[$i][$c]";
        $c++;} $c=0;
           # print "\t\t $arrayblosumwertesheetmax[$i]\t \t";
        foreach $c (0..8) { 
           # print "$sheetsequenzbest[$i][$c]";
        $c++;}$c=0;
        #print"\t\t $arraymergemax[$i]\n";
        delete $pdzdbname4[$i];
        delete $arrayblosumwertehelix4[$i];
        delete $arrayblosumwertesheet4[$i];
        delete $arraymergemax[$i];
        delete $sheetsequenzbest[$i];
        delete $helixsequenzbest[$i];
        
        $i = $pzdblaenge;
      }
      else {$i++;
      }
  }

$j++;
}
print "__________________________________________\n";
print "calculation finished\n";
print "__________________________________________\n";
#______________________________________________________________________________________________________________________________________________________________________
#Subroutinen

sub blosum80schleife {
$blosumzuordnung = Z;

if ($blosum1 eq A) {

    if($blosum2 eq A){
      $blosumzuordnung = 5; 
    }
    elsif($blosum2 eq R){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq N){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 0;  
    }
}
elsif ($blosum1 eq R) {

    if($blosum2 eq R){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq N){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2; 
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;
    }
}
elsif ($blosum1 eq N) {

    if($blosum2 eq N){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq D) {

    if($blosum2 eq D){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -6;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq C) {

    if($blosum2 eq C){
      $blosumzuordnung = 9;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -1;  
    }
}
elsif ($blosum1 eq Q) {

    if($blosum2 eq Q){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }

}
elsif ($blosum1 eq E) {

    if($blosum2 eq E){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq G) {

    if($blosum2 eq G){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq H) {

    if($blosum2 eq H){
      $blosumzuordnung = 8;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq I) {

    if($blosum2 eq I){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 3;  
    }
}
elsif ($blosum1 eq L) {

    if($blosum2 eq L){
      $blosumzuordnung = 4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 1;  
    }
}
elsif ($blosum1 eq K) {
    
    if($blosum2 eq K){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq M) {
    
    if($blosum2 eq M){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 1;  
    }
}
elsif ($blosum1 eq F) {

    if($blosum2 eq F){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = 3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -1;  
    }
}
elsif ($blosum1 eq P){
    
    if($blosum2 eq P){
      $blosumzuordnung = 8;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq S){
    
    if($blosum2 eq S){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -2;  
    }
}
elsif ($blosum1 eq T){
    
    if($blosum2 eq T){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 0;  
    }
}
elsif ($blosum1 eq W) {
    
    if($blosum2 eq W){
      $blosumzuordnung = 11;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq Y) {
    
    if($blosum2 eq Y){
      $blosumzuordnung = 7;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -2;  
    }
}
elsif ($blosum1 eq V){
    
    if($blosum2 eq V){
      $blosumzuordnung = 4;  
    }
}

#Ab hier zweite Runde: "Wenn Wert nich gefunden wurde, dreh die Werte um und wiederhole das Ganze"
#----------------------------------
if ($blosumzuordnung eq Z) {
 $hilfsblosum1 = $blosum1;
 $blosum1 = $blosum2;
 $blosum2 = $hilfsblosum1;
if ($blosum1 eq A) {

    if($blosum2 eq A){
      $blosumzuordnung = 5; 
    }
    elsif($blosum2 eq R){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq N){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 0;  
    }
}
elsif ($blosum1 eq R) {

    if($blosum2 eq R){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq N){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2; 
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;
    }
}
elsif ($blosum1 eq N) {

    if($blosum2 eq N){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq D){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq D) {

    if($blosum2 eq D){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq C){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -6;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq C) {

    if($blosum2 eq C){
      $blosumzuordnung = 9;  
    }
    elsif($blosum2 eq Q){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -1;  
    }
}
elsif ($blosum1 eq Q) {

    if($blosum2 eq Q){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq E){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }

}
elsif ($blosum1 eq E) {

    if($blosum2 eq E){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq G){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq G) {

    if($blosum2 eq G){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq H){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq H) {

    if($blosum2 eq H){
      $blosumzuordnung = 8;  
    }
    elsif($blosum2 eq I){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -4;  
    }
}
elsif ($blosum1 eq I) {

    if($blosum2 eq I){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq L){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 3;  
    }
}
elsif ($blosum1 eq L) {

    if($blosum2 eq L){
      $blosumzuordnung = 4;  
    }
    elsif($blosum2 eq K){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = 2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 1;  
    }
}
elsif ($blosum1 eq K) {
    
    if($blosum2 eq K){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq M){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq M) {
    
    if($blosum2 eq M){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq F){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 1;  
    }
}
elsif ($blosum1 eq F) {

    if($blosum2 eq F){
      $blosumzuordnung = 6;  
    }
    elsif($blosum2 eq P){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -3;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = 0;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = 3;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -1;  
    }
}
elsif ($blosum1 eq P){
    
    if($blosum2 eq P){
      $blosumzuordnung = 8;  
    }
    elsif($blosum2 eq S){
      $blosumzuordnung = -1;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -5;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq S){
    
    if($blosum2 eq S){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq T){
      $blosumzuordnung = 1;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -2;  
    }
}
elsif ($blosum1 eq T){
    
    if($blosum2 eq T){
      $blosumzuordnung = 5;  
    }
    elsif($blosum2 eq W){
      $blosumzuordnung = -4;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = 0;  
    }
}
elsif ($blosum1 eq W) {
    
    if($blosum2 eq W){
      $blosumzuordnung = 11;  
    }
    elsif($blosum2 eq Y){
      $blosumzuordnung = -2;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -3;  
    }
}
elsif ($blosum1 eq Y) {
    
    if($blosum2 eq Y){
      $blosumzuordnung = 7;  
    }
    elsif($blosum2 eq V){
      $blosumzuordnung = -2;  
    }
}
elsif ($blosum1 eq V){
    
    if($blosum2 eq V){
      $blosumzuordnung = 4;  
    }
}

}
}
#} until ($suchparameter eq 'exit');