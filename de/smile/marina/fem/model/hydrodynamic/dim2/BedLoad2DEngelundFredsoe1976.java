
/* ----- AGPL ------------------------------------------------------------------
 * Copyright (C) Peter Milbradt, 1996-2026
 *
 * This file is part of Marina.
 *
 * Marina is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation version 3.
 *
 * Marina is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU Affero General Public License for more details.
 *
 * contact: milbradt@smileconsult.de
 * smile consult GmbH
 * Schiffgraben 11
 * 30159 Hannover, Germany
 *
 */

package de.smile.marina.fem.model.hydrodynamic.dim2;

import de.smile.marina.PhysicalParameters;
import de.smile.marina.fem.DOF;
import de.smile.math.Function;

/**
 * Bedload-Transportformulierung nach Engelund und Fredsøe (1976).
 *
 * Engelund, F. & Fredsøe, J. (1976):
 * A Sediment Transport Model for Straight Alluvial Channels.
 * Hydrology Research, 7(5), 293-306.
 *
 * Berechnung der Sohlenfracht aus:
 *
 * 1. Wahrscheinlichkeit der Kornbewegung:
 *
 *    pEF = [1 + (PI * muD / (6 * (theta-thetaCr)))^4]^(-1/4)
 *
 * 2. Geschwindigkeit der bewegten Sedimentkoerner:
 *
 *    Ub = 10 * uStar * (1 - 0.7 * sqrt(thetaCr/theta))
 *
 * 3. Sohlenfracht:
 *
 *    qb = PI/6 * d50 * pEF * Ub
 *
 * Der Transportvektor wird in Richtung der
 * Bodenschubspannung berechnet.
 *
 * @author Peter Milbradt
 */
public class BedLoad2DEngelundFredsoe1976
        implements BedLoad2DFormulation {

    /* Gueltigkeitsbereich fuer Sand */
    private static final double dmin = 0.15E-3;
    private static final double dminTenth = dmin / 10.;

    /* Dynamischer Reibungskoeffizient */
    private static final double MU_D = 0.51;

    /* Faktor fuer die Geschwindigkeit bewegter Sedimentkoerner */
    private static final double A_UB = 10.0;

    @Override
    public String toString() {
        return "Engelund & Fredsoe 1976";
    }

    /**
     * Sohlenfracht nach Engelund und Fredsoe (1976).
     *
     * @param dof
     * @return Vektor des Sedimenttransportes
     */
    @Override
    public double[] getLoadVector(DOF dof) {

        SedimentModel2DData smd =
                SedimentModel2DData.extract(dof);

        smd.bedload = 0.;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        final CurrentModel2DData cmd =
                CurrentModel2DData.extract(dof);

        double tauB = smd.tauB;

        /*
         * Beruecksichtigung des Welleneinflusses
         * analog zur Engelund-Hansen-Implementierung.
         */
        WaveHYPModel2DData wmd =
                WaveHYPModel2DData.extract(dof);

        if (wmd != null) {
            tauB += cmd.rho * PhysicalParameters.G
                    / Math.max(
                            Function.sqr(5.),
                            Math.pow(
                                    (cmd.totaldepth < CurrentModel2D.WATT)
                                            ? CurrentModel2D.WATT
                                            : cmd.totaldepth,
                                    1. / 3.)
                                    * Function.sqr(
                                            Math.min(
                                                    cmd.kst,
                                                    CurrentModel2DData
                                                            .Nikuradse2Strickler(
                                                                    2.5 * smd.d50)))
                    )
                    * wmd.bottomvelocity
                    * wmd.bottomvelocity;
        }

        if (tauB < 1.e-10) {
            return smd.bedloadVector;
        }

        /*
         * Plausibilitaetspruefung der Eingangsparameter
         */
        if (smd.d50 <= 0.
                || smd.tau_cr <= 0.
                || cmd.rho <= 0.) {
            return smd.bedloadVector;
        }

        /*
         * Shields-Parameter
         *
         * theta = tauB /
         *         ((rhoSed-rhoWater)*g*d50)
         */
        final double theta =
                tauB /
                ((PhysicalParameters.RHO_SEDIM - cmd.rho)
                        * PhysicalParameters.G * smd.d50);

        /*
         * Kritischer Shields-Parameter
         */
        final double thetaCr =
                smd.tau_cr /
                ((PhysicalParameters.RHO_SEDIM - cmd.rho)
                        * PhysicalParameters.G * smd.d50);

        /*
         * Keine Sedimentbewegung unterhalb
         * der kritischen Schubspannung.
         */
        if (theta <= thetaCr || thetaCr <= 0.) {
            return smd.bedloadVector;
        }

        /*
         * Schubspannungsgeschwindigkeit
         *
         * uStar = sqrt(tauB/rhoWater)
         */
        final double uStar =
                Math.sqrt(tauB / cmd.rho);

        /*
         * Wahrscheinlichkeit der Kornbewegung
         * nach Engelund und Fredsoe (1976).
         */
        final double pEF =
                Math.pow(
                        1. + Math.pow(
                                Math.PI * MU_D
                                        / (6. * (theta - thetaCr)),
                                4.),
                        -0.25);

        /*
         * Geschwindigkeit der bewegten Sedimentkoerner
         *
         * Ub = 10*uStar*(1-0.7*sqrt(thetaCr/theta))
         */
        final double Ub =
                A_UB * uStar
                        * (1. - 0.7 * Math.sqrt(thetaCr / theta));

        /*
         * Sohlenfracht nach Engelund und Fredsoe
         *
         * qb = PI/6 * d50 * pEF * Ub
         *
         * Einheit: m2/s
         */
        smd.bedload =
                Math.PI / 6.
                        * smd.d50
                        * pEF
                        * Ub;

        /*
         * Beruecksichtigung des Korrekturfaktors
         * fuer die Sohlenneigung.
         */
        smd.bedload *= smd.lambda;

        /*
         * Abminderung bei sehr kleinen Korngroessen,
         * analog zur Engelund-Hansen-Implementierung.
         */
        if (smd.d50 < dmin) {
            smd.bedload *= Math.max(
                    0.,
                    (smd.d50 - dminTenth)
                            / (dmin - dminTenth));
        }

        /*
         * Nicht mehr Sediment transportieren,
         * als ueber dem nicht erodierbaren Horizont
         * vorhanden ist.
         */
        smd.bedload = Math.min(
                cmd.cv * Math.max(0., smd.zh - smd.z)
                        * (1. - smd.porosity),
                smd.bedload);

        /*
         * Transportvektor in Richtung der
         * Bodenschubspannung.
         */
        final double norm =
                Math.hypot(cmd.tauBx, cmd.tauBy);

        if (norm > 1.e-20) {
            smd.bedloadVector[0] =
                    smd.bedload * cmd.tauBx / norm;

            smd.bedloadVector[1] =
                    smd.bedload * cmd.tauBy / norm;
        }

        return smd.bedloadVector;
    }
}

