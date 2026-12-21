/* ----- AGPL ------------------------------------------------------------------
 * Copyright (C) Peter Milbradt, 1996-2026

 * This file is part of Marina.

 * Marina is free software: you can redistribute it and/or modify              
 * it under the terms of the GNU Affero General Public License as               
 * published by the Free Software Foundation version 3.
 * 
 * Marina is distributed in the hope that it will be useful,                  
 * but WITHOUT ANY WARRANTY; without even the implied warranty of               
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                
 * GNU Affero General Public License for more details.                          
 *                                                                              
 * You should have received a copy of the GNU Affero General Public License     
 * along with Marina.  If not, see <http://www.gnu.org/licenses/>.             
 *                                                                               
 * contact: milbradt@smileconsult.de                                        
 * smile consult GmbH                                                           
 * Schiffgraben 11                                                                 
 * 30159 Hannover, Germany 
 * 
 */
package de.smile.marina.fem.model.hydrodynamic.dim2;

import de.smile.geom.LinearPoint;
import de.smile.geom.MetricPoint;
import de.smile.marina.PhysicalParameters;
import static de.smile.math.Function.sqr;
import java.util.function.Function;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Beschreibung der Sedimenteigenschaften
 *
 * @author Peter Milbradt
 * @version 4.12.4
 */
public class SedimentProperties implements Cloneable, MetricPoint<SedimentProperties>, LinearPoint<SedimentProperties> {
    public static enum CriticalShieldsFunction {
        /** Classic
         * Shields-Kurve in der Parametrisierung nach van Rijn (1984) ueber den dimensionslosen Korndurchmesser D*:
         * 0.24/D* (D* < 4), 0.14 D*^-0.64 (4..10), 0.04 D*^-0.1 (10..20), 0.013 D*^0.29 (20..150), 0.055 (D* > 150).
         * Abgewandelt: unterhalb D* = 4 werden 0.109 D*^-0.5 und 0.218/D* (begrenzt bei D* = 1.66) verwendet. Die
         * Stueckgrenzen liegen in den Schnittpunkten der benachbarten Kurvenstuecke, damit die Funktion stetig ist
         * (van Rijn springt an den Grenzen um bis zu 4.5 %):
         * 4: 0.218/D* = 0.109 D*^-0.5, 5.9764 = (0.14/0.109)^(1/0.14), 10.1750 = (0.14/0.04)^(1/0.54),
         * 17.8477 = (0.04/0.013)^(1/0.39), 144.5662 = (0.055/0.013)^(1/0.29)
         * van Rijn, L.C. (1984a): Sediment transport, part I: Bed Load Transport. In: Journal of Hydraulic
         * Engineering, Vol. 110, No. 10, pp. 1431-1456
         */
        Shields((Double D1) -> {
            if (D1 <= 1.66) {
                return 0.13132530120481928; // = 0.218 / 1.66
            }
            if (D1 <= 4.) {
                return 0.218 / D1;
            }
            if (D1 <= 5.9763985989992285) {
                return 0.109 * Math.pow(D1, -0.5);
            }
            if (D1 <= 10.17497651420313) {
                return 0.14 * Math.pow(D1, -0.64);
            }
            if (D1 <= 17.847653494585362) {
                return 0.04 * Math.pow(D1, -0.1);
            }
            if (D1 <= 144.56617152204674) {
                return 0.013 * Math.pow(D1, 0.29);
            }
            return 0.055;
        }),
        /**
         * Kritischer Shields-Parameter nach Soulsby, R.L., Whitehouse, R.J.S.,
         * 1997. Threshold of sediment motion in coastal environ-ments. Pacific
         * Coasts and Ports?97: Proceedings of the 13th Australasian Coastaland
         * Ocean Engineering Conference and the 6th Australasian Port and
         * Harbour Conference. Centre for Advanced Engineering, University of
         * Canterbury, Christchurch,pp. 145?150. diese Formulierung ist sehr
         * nahe an der urspruenglichen Formulierung von Shields initiation of
         * motion (movement of particles along the bed)
         */
        Soulsby((Double D) -> 0.3 / (1. + 1.2 * D) + 0.055 * (1. - Math.exp(-0.02 * D))),
        /**
         * kritische Schubspannung in der Formulierung nach Soulsby 1997
         * angepasst, so dass fuer grosze Korngroeszen dem von Knoroz entspricht
         */
        SoulsbyKnoroz((Double D) -> 0.3 / (1. + 1.2 * D) + 0.033 * (1. - Math.exp(-0.02 * D))), // auch fuer grobe Sedimente, z.B. Rhein und Donau
        Sisyphe((Double D) -> 0.45 / (1. + 1.2 * D) + 0.0267 * (1. - Math.exp(-0.03 * D))),
        /**
         * van Rijn, L.,C. (1984a): Sediment transport, part I: Bed Load
         * Transport. In: Journal of Hydraulic Engineering, Vol. 110, No. 10,
         * pp. 1431?1456
         */
        VanRijn((Double D) -> 0.3 / (1. + D) + 0.1 * (1. - Math.exp(-0.005 * D))),
        /**
         * Angepasste kritische Shieldsspannung nach Knoroz Gladkow/Soehngen:
         * Modellierung des Geschiebetransports mit unterschiedlicher
         * Korngroesse in Fluessen (BAW-Karlsruhe)
         * Wie Shields (Classic) mit stetigen Stueckgrenzen, ab D* = 25 konstant 0.013 * 25^0.29.
         */
        Knoroz((Double D1) -> {
            if (D1 <= 1.66) {
                return 0.13132530120481928; // = 0.218 / 1.66
            }
            if (D1 <= 4.) {
                return 0.218 / D1;
            }
            if (D1 <= 5.9763985989992285) {
                return 0.109 * Math.pow(D1, -0.5);
            }
            if (D1 <= 10.17497651420313) {
                return 0.14 * Math.pow(D1, -0.64);
            }
            if (D1 <= 17.847653494585362) {
                return 0.04 * Math.pow(D1, -0.1);
            }
            if (D1 <= 25.) {
                return 0.013 * Math.pow(D1, 0.29);
            }
            return 0.03306328150936047; // = 0.013 * 25^0.29
        }),
        /**
         * kritische Schubspannung nach Julien 2001 
         */
        Julien((Double D) -> {
            final double d50 = D / Math.pow(PhysicalParameters.G * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER / (PhysicalParameters.KINVISCOSITY_WATER * PhysicalParameters.KINVISCOSITY_WATER), 1. / 3.);
            return 0.3 * Math.exp(-D / 3.) + 0.06 * getInnerFrictionAngle(d50) * (1. - Math.exp(-D / 20.)); // original
        }),
        /**
         * kritische Schubspannung nach Julien 2001 mit Anpassung um fuer grosze
         * Koerner diese Formulierung liefert fuer grosze Korndurchmesser
         * wesentlich kleinere Kritische Schubspannungen als die urspruenglichen
         * Formulierung von Shields, ist nicht monoton wachsend - ungeeignet als
         * inverse Funktion
         */
        JulienKnoroz((Double D) -> {
            final double d50 = D / Math.pow(PhysicalParameters.G * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER / (PhysicalParameters.KINVISCOSITY_WATER * PhysicalParameters.KINVISCOSITY_WATER), 1. / 3.);
            return 0.3 * Math.exp(-D / 3.) + 0.039 * getInnerFrictionAngle(d50) * (1. - Math.exp(-D / 10.)); // Peter's Anpassung um fuer grosze Koerner einen Transport zu erhalten
        });

        private final Function<Double, Double> function;

        CriticalShieldsFunction(Function<Double, Double> f) {
            this.function = f;
        }

        public double getCFS(double D) {
            return function.apply(D);
        }
    }

    CriticalShieldsFunction cfs = CriticalShieldsFunction.JulienKnoroz;

    public static final double n_trapez = .26; // Porosity bei Einkorn und Trapetzlagerung

    public double dmin = 0.042E-3; // [m] kleinstes verfuegbares Korn (entspricht in etwa d_05/2.)
    public double d50 = 0.42E-3; // [m] mittlerer Kordurchmesser, wenn eine Verteilung da ist soll dieser Wert berechnet werden
    public double dmax = 4.2E-3; // [m] groesztes verfuegbares Korn (entspricht in etwa d_95*2.)

    public double k = .6 / ((1. - ((dmax + dmin) / 2.) / dmax) * (1. - dmin / ((dmax + dmin) / 2.)));
    public double initialSorting = 1;
    public double sorting = initialSorting * (1. - d50 / dmax) * (1. - dmin / d50) * k;

    public double wc = getWC_WuAndWang(d50); // [m/s] Sinkgeschwindigkeit

    public double porosity = getPorosityLogistic(d50, sorting);
    public double consolidation = (n_trapez / (1. + sorting * Math.sqrt(wc))) / porosity; // 1 wenn minmaler Zwischenraum - Boden maximal konsolidiert - fest!

    public double innerFrictionAngle = getInnerFrictionAngle(d50);
    double D = d50 * Math.pow(PhysicalParameters.G * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER / (PhysicalParameters.KINVISCOSITY_WATER * PhysicalParameters.KINVISCOSITY_WATER), 1.0 / 3.0); // dimensionsloser Teilchendurchmesser

    public SedimentProperties() {
        this(0.42E-3);
    }

    public SedimentProperties(double lowerGrainSize, double d50, double upperGrainSize, double initialSorting) {
        super();
        this.dmin = lowerGrainSize;
        this.d50 = d50;
        this.dmax = upperGrainSize;
        this.initialSorting = initialSorting;
        this.initalUpdate();
    }

    /**
     * Konstruktor
     *
     * @param d50 [m]
     */
    public SedimentProperties(double d50) {
        this(d50 / 10., d50, d50 * 10., 1.);
    }

    /**
     * Konstruktor
     *
     * @param d50 [m]
     * @param initialSorting 0 Einkrinmaterial, ..
     */
    public SedimentProperties(double d50, double initialSorting) {
        this(d50 / 10., d50, d50 * 10., initialSorting);
    }

    public void setProperties(String line) throws Exception {
//        new String[] {"nodenumber ; x ; y ; z [m] in depth ; dmax [mm] ; d50 [mm] ; dmin [mm] ; meanInitialSorting ; porosity ; consolidation ; time [s] since 01.01.1970 ; Datum"};
        String[] seperated = line.split(";");
        dmax = Double.parseDouble(seperated[4].trim()) / 1000.;
        d50 = Double.parseDouble(seperated[5].trim()) / 1000.;
        dmin = Double.parseDouble(seperated[6].trim()) / 1000.;
        initialSorting = Double.parseDouble(seperated[7].trim());
        this.initalUpdate();
        porosity = Double.parseDouble(seperated[8].trim());
        consolidation = Double.parseDouble(seperated[9].trim());
    }

    /**
     * update Sedimentparameter
     *
     * @param lowerGrainSize [m]
     * @param d50 [m]
     * @param upperGrainSize [m]
     * @param initialSorting 0 Einkornmaterial, ..
     */
    public final void update(double lowerGrainSize, double d50, double upperGrainSize, double initialSorting) {
        this.dmin = lowerGrainSize;
        this.d50 = d50;
        this.dmax = upperGrainSize;
        this.initialSorting = initialSorting;
        this.initalUpdate();
    }

    /**
     * update Sedimentparameter
     *
     * @param lowerGrainSize [m]
     * @param d50 [m]
     * @param upperGrainSize [m]
     */
    public final void update(double lowerGrainSize, double d50, double upperGrainSize) {
        this.dmin = lowerGrainSize;
        this.d50 = d50;
        this.dmax = upperGrainSize;
        this.initalUpdate();
    }

    /**
     * Update the dependent attributes
     */
    final void update() {
        this.D = d50 * Math.pow(PhysicalParameters.G * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER / (PhysicalParameters.KINVISCOSITY_WATER * PhysicalParameters.KINVISCOSITY_WATER), 1. / 3.);
        this.sorting = initialSorting * (1. - d50 / dmax) * (1. - dmin / d50) * k;
        this.wc = getWC_WuAndWang(d50);
        this.porosity = getPorosityLogistic(d50, sorting, wc);
        consolidation = (n_trapez / (1. + sorting * Math.sqrt(wc))) / porosity; // 1 wenn minmaler Zwischenraum - Boden maximal konsolidiert - fest!
        this.innerFrictionAngle = getInnerFrictionAngle(d50);
    }

    /**
     * initalization of the dependent attributes
     */
    final void initalUpdate() {
        if (dmin > dmax) {
            System.out.println("dmin>dmax an einem Knoten");
            System.exit(0);
        }
        d50 = Math.min(0.99 * dmax, d50);
        d50 = Math.max(1.01 * dmin, d50);
        this.k = .6 / ((1. - ((dmax + dmin) / 2.) / dmax) * (1. - dmin / ((dmax + dmin) / 2.)));
        this.update();
    }

    /**
     * Umrechnung der phi-Skala [phi] auf metrischer Skala [mm]
     *
     * @param phi
     * @return Korndurchmesser in [mm]
     */
    public static double phi2d(double phi) {
        return Math.pow(2., -phi);
    }

    /**
     * Umrechnung der metrischer Skala [mm] in die phi-Skala
     *
     * @param d Durchmesser in [mm]
     * @return phi
     */
    public static double d2phi(double d) {
        if (d <= 0.0) {
            throw new ArithmeticException("range exception");
        }
        return -Math.log(d) / Math.log(2.);
//        return -SpecialFunction.log2(d);
    }

    /**
     * gibt den inneren Reibungswinkel als tan(theta) zurueck
     *
     * @param d50 [m]
     * @return
     */
    public static double getInnerFrictionAngle(double d50) {
        if (d50 <= 0.063E-3) {
            return 0.45; // Winkel ca. 25 Grad
        }
        if (d50 >= 5E-3) {
            return 0.84; // Winkel ca. 40 Grad
        }
        double lambda = (d50 - 0.063E-3) / (5E-3 - 0.063E-3);
        return lambda * 0.84 + (1 - lambda) * 0.45;
    }

    /**
     * Porosity
     *
     * @param d50 in [m]
     * @return porosity between 0 (pur Sediment) and 1 (pur Water)
     */
    public static double getPorosity(double d50) {
        return getPorosityLogistic(d50);
    }

    /**
     * Porosity
     *
     * @param d50 in [m]
     * @param sorting (0 Einkron, 1 gut gemischt, grosz - breites Kornspektrum)
     * @return porosity between 0 (pur Sediment) and 1 (pur Water)
     */
    public static double getPorosity(double d50, double sorting) {
        return getPorosity(d50) / (1.0 + sorting * Math.sqrt(getWC(d50)));
    }

    /**
     * porosity based on a best fitted logistic relationship Robert J. Wilson,
     * Douglas C. Speirs, Alessandro Sabatino, and Michael R. Heath A synthetic
     * map of the north-west European Shelf sedimentary environment for
     * applications in marine science Earth Syst. Sci. Data, 10, 109?130, 2018
     * https://doi.org/10.5194/essd-10-109-2018
     *
     * @param d50 in [m]
     * @return porosity - the value is always greater than 0.26, the prostity of
     * a ball packing of the same size
     */
    public static double getPorosityLogistic(double d50) {
        final double p1 = -0.436;
        final double p2 = 0.366;
        final double p3 = -1.227;
        final double p4 = -0.27;
        return Math.pow(10, p1 + p2 / (1 + Math.exp(-(Math.log10(d50 * 1000.0) - p3) / p4)));
    }

    /**
     * porosity based on a best fitted logistic relationship Robert J. Wilson,
     * Douglas C. Speirs, Alessandro Sabatino, and Michael R. Heath A synthetic
     * map of the north-west European Shelf sedimentary environment for
     * applications in marine science Earth Syst. Sci. Data, 10, 109?130, 2018
     * https://doi.org/10.5194/essd-10-109-2018
     *
     * @param d50 in [m]
     * @param sorting (0 Einkron, 1 gut gemischt, grosz - breites Kornspektrum)
     * @return
     */
    public static double getPorosityLogistic(double d50, double sorting) {
        return getPorosityLogistic(d50) / (1.0 + sorting * Math.sqrt(getWC_WuAndWang(d50)));
    }

    /**
     * porosity based on a best fitted logistic relationship Robert J. Wilson,
     * Douglas C. Speirs, Alessandro Sabatino, and Michael R. Heath A synthetic
     * map of the north-west European Shelf sedimentary environment for
     * applications in marine science Earth Syst. Sci. Data, 10, 109?130, 2018
     * https://doi.org/10.5194/essd-10-109-2018
     *
     * @param d50 in [m]
     * @param sorting (0 Einkron, 1 gut gemischt, grosz - breites Kornspektrum)
     * @param wc Settling velocity [m/s]
     * @return
     */
    public static double getPorosityLogistic(double d50, double sorting, double wc) {
        return getPorosityLogistic(d50) / (1.0 + sorting * Math.sqrt(wc));
    }

    /**
     * Settling velocity actual based on Wu and Wang
     *
     * @param d50 [m]
     * @return settling velocity [m/s]
     */
    static double getWC(double d50) {
        return getWC_WuAndWang(d50);
    }

    /**
     * Settling velocity, Wu and Wang 2006, JoHE, 2006, grain shape factor = 0.7
     *
     * @param d50 [m]
     * @return settling velocity [m/s]
     */
    final static double Sf = 0.7; // Formparameter fuer das Korn 1 ist kugel, 0.7 natuerlich, 0.3 unfoermig
    final static double M = 53.5 * Math.exp(-0.65 * Sf);
    final static double N = 5.65 * Math.exp(-2.5 * Sf);
    final static double n = 0.7 + 0.9 * Sf;

    public static double getWC_WuAndWang(double d50) {

        double D = d50 * Math.pow(PhysicalParameters.G * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER / (PhysicalParameters.KINVISCOSITY_WATER * PhysicalParameters.KINVISCOSITY_WATER), 1. / 3.);

        return M / N * PhysicalParameters.KINVISCOSITY_WATER / d50 * Math.pow(Math.sqrt(1. / 4. + Math.pow(4. / 3. * N / M / M * D * D * D, 1. / n)) - 1. / 2., n);
    }
    
    /**
     * Modifiziert die Schubspannungs-Komponenten basierend auf der Hangneigung
     * (in Anlehnung an Schoklitsch).
     *
     * @param dzdx   Bodenänderung in X
     * @param dzdy   Bodenänderung in Y
     * @param tauX   Originale Schubspannung in X
     * @param tauY   Originale Schubspannung in Y
     * @param phi    Reibungswinkel (Radians)
     * @return Ein Array mit {tauX_neu, tauY_neu}
     */
    public static double[] getSlopeCorrectedTau(double dzdx, double dzdy, double tauX, double tauY, double phi) {
        
        // 1. Gradienten-Betrag (Steigung)
        double gradMag = Math.sqrt(dzdx * dzdx + dzdy * dzdy);

        // Bei flachem Boden: Keine Änderung
        if (gradMag < 1.0e-6) {
            return new double[]{tauX, tauY};
        }

        // 2. Betrag der Schubspannung
        double tauMag = Math.sqrt(tauX * tauX + tauY * tauY);
        if (tauMag < 1.0e-6) {
            return new double[]{0.0, 0.0};
        }

        // 3. Skalarprodukt und Cosinus (Winkel zwischen Strömung und Hangneigung)
        double dotProduct = -1.0 * (tauX * dzdx) + (tauY * dzdy);
        double cosTheta = dotProduct / (tauMag * gradMag);

        // Clamping (Sicherheit gegen Rundungsfehler)
        if (cosTheta > 1.0) cosTheta = 1.0;
        if (cosTheta < -1.0) cosTheta = -1.0;

        // 4. Beta (Hangneigungswinkel)
        double slopeAngleBeta = Math.atan(gradMag);

        // 5. Berechnung des Schoklitsch-Faktors K
        // K = sin(phi + cosTheta * beta) / sin(phi)
        double termInsideSin = phi + (cosTheta * slopeAngleBeta);
        
        // Sicherheitscheck: Verhindert negative Argumente im Sinus (physikalisch unmöglich, aber numerisch denkbar)
        // Wenn termInsideSin <= 0, würde das Sediment von alleine Rutschen (Hangneigung > Reibungswinkel)
        if (termInsideSin <= 0.0001) {
             // Extremfall: Das Sediment ist instabil. 
             // Man könnte Tau hier extrem erhöhen, um "Lawinen" zu simulieren.
             // Wir setzen einen Mindestwert für den Sinus-Term.
             termInsideSin = 0.0001; 
        }

        double factorK = Math.sin(termInsideSin) / Math.sin(phi);

        // 6. Anwendung auf Tau ("Inverse" Anwendung)
        // Tau_eff = Tau_orig / K
        // Damit wir nicht durch 0 teilen:
        if (factorK < 1.0e-4) factorK = 1.0e-4;

        double correction = 1.0 / factorK;

        return new double[]{tauX * correction, tauY * correction};
    }
    
    public double getCriticalShearStressSchoklitsch(
            double dzdx,
            double dzdy,
            double tauX,
            double tauY,
            double tauC0
    ) {
        return calculateCriticalShearStressSchoklitsch(
                dzdx, dzdy, tauX, tauY, tauC0, getInnerFrictionAngle(d50)
        );
    }
    
    /**
     * Berechnet die kritische Schubspannung nach dem modifizierten Ansatz von Schoklitsch.
     *
     * @param dzdx   Änderung der Bodenhöhe in x-Richtung
     * @param dzdy   Änderung der Bodenhöhe in y-Richtung
     * @param tauX   Komponente der aktuellen Schubspannung in x-Richtung (Fließrichtung)
     * @param tauY   Komponente der aktuellen Schubspannung in y-Richtung
     * @param tauC0  Kritische Schubspannung auf ebener Sohle (Shields)
     * @param phi    Innerer Reibungswinkel (Angle of Repose) in Bogenmaß (Radians)!
     * @return Die korrigierte kritische Schubspannung (tau_c)
     */
    public static double calculateCriticalShearStressSchoklitsch(
            double dzdx,
            double dzdy,
            double tauX,
            double tauY,
            double tauC0,
            double phi
    ) {
        // 1. Betrag des Bodengradienten (Steigung)
        // Entspricht ||grad zB||
        double gradMag = Math.sqrt(dzdx * dzdx + dzdy * dzdy);

        // Sonderfall: Wenn der Boden flach ist (Steigung nahe 0), 
        // ist keine Korrektur nötig (und wir vermeiden Division durch Null).
        if (gradMag < 1.0e-6) {
            return tauC0;
        }

        // 2. Betrag der aktuellen Schubspannung (Vektorlänge von tau)
        // Entspricht ||tau||
        double tauMag = Math.sqrt(tauX * tauX + tauY * tauY);

        // Wenn keine Strömung da ist, Rückfall auf Basiswert
        if (tauMag < 1.0e-6) {
            return tauC0;
        }

        // 3. Skalarprodukt von tau und grad zB
        // Entspricht Vektor(tau) * Vektor(grad zB)
        double dotProduct = -1.0 * (tauX * dzdx) + (tauY * dzdy);

        // 4. Berechnung des Cosinus-Terms (der Bruch in der Formel)
        // cos(theta) = (a . b) / (|a| * |b|)
        double cosTheta = dotProduct / (tauMag * gradMag);

        // Sicherheitsmaßnahme: Durch Fließkomma-Ungenauigkeiten kann der Wert
        // theoretisch leicht über 1.0 oder unter -1.0 rutschen -> korrigieren.
        if (cosTheta > 1.0) cosTheta = 1.0;
        if (cosTheta < -1.0) cosTheta = -1.0;

        // 5. Der Term arctan(||grad zB||)
        // Das ist faktisch der Neigungswinkel des Bodens (Beta)
        double slopeAngleBeta = Math.atan(gradMag);

        // 6. Zusammensetzen des Terms innerhalb des Sinus
        // sin(phi + (cosTheta * slopeAngleBeta))
        double termInsideSin = phi + (cosTheta * slopeAngleBeta);

        // 7. Finale Berechnung
        // tau_c = (sin(...) / sin(phi)) * tau_c0
        double tauC = (Math.sin(termInsideSin) / Math.sin(phi)) * tauC0;

        // Sicherheit: Kritische Schubspannung sollte nicht negativ sein
        return Math.max(0.0, tauC);
    }
    
    public static void mainTest(String... args) {
        double d50=1e-4;
        System.out.println("Initial d50: " + d50);
        System.out.println("wc: " + getWC_WuAndWang(d50));
        
        d50=1e-3;
        System.out.println("Initial d50: " + d50);
        System.out.println("wc: " + getWC_WuAndWang(d50));

        d50=1e-2;
        System.out.println("Initial d50: " + d50);
        System.out.println("wc: " + getWC_WuAndWang(d50));

    }
    
    /**
     * Durchlaessigkeit (hydraulische Leitfaehigkeit) nach Kozeny-Carman, based on Bear, J.: Dynamics of Fluids in Porous Media,
     * Elsevier, New York, USA, 1972: K = g / nu * n**3 / (180 * (1 - n)**2) * d50**2
     *
     * @param d50 in mm
     * @param porosity between 0 an 1
     * @return Durchlaessigkeit K in m/s (die intrinsische Permeabilitaet in m**2 ist K * nu / g)
     */
    public static double getPermeabilityBear1972(double d50, double porosity) {
        final double d = d50 * 1.E-3; // [m]
        return PhysicalParameters.G / PhysicalParameters.KINVISCOSITY_WATER
                * porosity * porosity * porosity / 180. / (1. - porosity) / (1. - porosity) * d * d;
    }

    @Override
    public SedimentProperties clone() throws CloneNotSupportedException {
        SedimentProperties rvalue = (SedimentProperties) super.clone();
        rvalue.dmax = dmax; // [m] groesztes verfuegbares Korn (entspricht in etwa d_95*2)
        rvalue.d50 = d50; // [m] mittlerer Kordurchmesser, wenn eine Verteilung da ist soll dieser Wert berechnet werden
        rvalue.dmin = dmin; // [m] kleinstes verfuegbares Korn (entspricht in etwa d_05/2)
        rvalue.initialSorting = initialSorting;
        rvalue.sorting = sorting;
        rvalue.wc = wc; // [m/s] Sinkgeschwindigkeit
        rvalue.porosity = porosity;
        rvalue.consolidation = consolidation; // 1 wenn minmaler Zwischenraum - fest!
        return rvalue;
    }

    @Override
    public double distance(SedimentProperties y) {
        return Math.sqrt(sqr(this.dmax - y.dmax)
                + sqr(this.d50 - y.d50)
                + sqr(this.dmin - y.dmin)
                + sqr(this.initialSorting - y.initialSorting)
                + sqr(this.consolidation - y.consolidation)
        );
    }

    @Override
    public SedimentProperties add(SedimentProperties point) {
        try {
            SedimentProperties rvalue = this.clone();
            rvalue.dmax += point.dmax;
            rvalue.d50 += point.d50;
            rvalue.dmin += point.dmin;
            rvalue.initialSorting += point.initialSorting;
            rvalue.sorting += point.sorting;
            rvalue.wc += point.wc; // [m/s] Sinkgeschwindigkeit
            rvalue.porosity += point.porosity;
            rvalue.consolidation += point.consolidation; // 1 wenn minmaler Zwischenraum - fest!
            return rvalue;
        } catch (CloneNotSupportedException ex) {
            Logger.getLogger(SedimentProperties.class.getName()).log(Level.SEVERE, null, ex);
        }
        return null;
    }

    @Override
    public SedimentProperties sub(SedimentProperties point) {
        try {
            SedimentProperties rvalue = this.clone();
            rvalue.dmax -= point.dmax;
            rvalue.d50 -= point.d50;
            rvalue.dmin -= point.dmin;
            rvalue.initialSorting -= point.initialSorting;
            rvalue.sorting -= point.sorting;
            rvalue.wc -= point.wc; // [m/s] Sinkgeschwindigkeit
            rvalue.porosity -= point.porosity;
            rvalue.consolidation -= point.consolidation; // 1 wenn minmaler Zwischenraum - fest!
            return rvalue;
        } catch (CloneNotSupportedException ex) {
            Logger.getLogger(SedimentProperties.class.getName()).log(Level.SEVERE, null, ex);
        }
        return null;
    }

    @Override
    public SedimentProperties mult(double scalar) {
        try {
            SedimentProperties rvalue = this.clone();
            rvalue.dmax *= scalar;
            rvalue.d50 *= scalar;
            rvalue.dmin *= scalar;
            rvalue.initialSorting *= scalar;
            rvalue.sorting *= scalar;
            rvalue.wc *= scalar; // [m/s] Sinkgeschwindigkeit
            rvalue.porosity *= scalar;
            rvalue.consolidation *= scalar; // 1 wenn minmaler Zwischenraum - fest!
            return rvalue;
        } catch (CloneNotSupportedException ex) {
            Logger.getLogger(SedimentProperties.class.getName()).log(Level.SEVERE, null, ex);
        }
        return null;
    }

}
