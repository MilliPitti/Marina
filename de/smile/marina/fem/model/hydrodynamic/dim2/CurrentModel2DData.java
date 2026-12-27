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

import bijava.math.ifunction.*;
import de.smile.marina.PhysicalParameters;
import de.smile.marina.fem.DOF;
import de.smile.marina.fem.FElement;
import de.smile.marina.fem.FTriangle;
import de.smile.marina.fem.ModelData;
import de.smile.marina.fem.model.hydrodynamic.dim2.weirs.TimeDependentWeir;
import static de.smile.math.Function.sqr;
import static java.lang.Math.abs;
import static java.lang.Math.log10;
import static java.lang.Math.sqrt;
import java.util.*;

/**
 * ModelDatas for shallow water equations
 *
 * @version 4.12.6
 * @author Peter Milbradt
 */
public class CurrentModel2DData extends SurfaceWaterModelData {

    private static int id = NO_MODEL_DATA;  
    // Zustandsgroessenen
    public double u = 0., dudt = 0.;       // velocity in x-direction
    public double v = 0., dvdt = 0.;       // velocity in y-direction
    public double cv = 0.;           // norm of the velocity

    public double _dhdx = 0., _dhdy = 0., dhdx = 0., dhdy = 0.;    // wird nur fuer UnderFlowTopoWeir verwendet TODO elementieren?

    public double rho = PhysicalParameters.RHO_WATER_0;  // waterdensety by temperature 4 Grad C
    public double temp = 4.;      // [Grad C]
    
    double bottomFrictionCoefficient; // Reibungsbeiwert oder Reibungskoeffizient der die Stroemung bremst

    public double tau_windx, tau_windy;     // wind stress koeffizient

    // Zwischenergebnisse der rechte Seite
    double ru = 0., rv = 0., reta = 0.;

    // boudary conditions
    public ScalarFunction1d sourceQ = null;
    public ScalarFunction1d sourceh = null;
    public double source_dhdt = 0.;
    public TimeDependentWeir bWeir = null;

    // Outflow-Randbedingungen, bei denen die Stroemung nur aus dem Gebiet herausgeht, aber nicht hinein, z.B. gesetzter WasserstandRB, werden mit extrapolierten Wasserstandswerten berechnet, damit die Stroemung nicht in das Gebiet hinein geht, wenn der gesetzte Wasserstand zu hoch ist. Das ist wichtig bei Dammbruchsimulationen, damit die Stroemung nicht in das Gebiet hinein geht, wenn der gesetzte Wasserstand zu hoch ist. Bei einem Outflow wird die Stroemung nur aus dem Gebiet herausgehen, aber nicht hinein, z.B. gesetzter WasserstandRB
    boolean outflow = false; // true, wenn die Randbedingung ein Outflow ist, die Stroemung nur aus dem Gebiet herausgeht, aber nicht hinein, z.B. gesetzter WasserstandRB
    private DOF leftDof, rightDof; // fuer die restrictVelocityToOutflow bei Outflow-Randbedingungen
    private double dx1, dy1, dx2, dy2; // nach außen gerichteten Normalenvektor zu den benachbarten Kanten (dof, neighbor)

    public CurrentModel2DData(DOF dof) {
        super(dof);
        id = SEARCH_MODEL_DATA;
    }

    public static CurrentModel2DData extract(DOF dof) {
        if (id == NO_MODEL_DATA) {
            return null;
        }
        if (id == SEARCH_MODEL_DATA) {
            Iterator<ModelData> modeldatas = dof.allModelDatas();
            while (modeldatas.hasNext()) {
                ModelData md = modeldatas.next();
                if (md instanceof CurrentModel2DData currentModel2DData) {
                    id = dof.getIndexOf(md);
                    return currentModel2DData;
                }
            }
            id = NO_MODEL_DATA;
        } else {
            return (CurrentModel2DData) dof.getModelData(id);
        }
        return null;
    }

    /**
     *
     * @param ks in m
     * @return in m**1/3 / s
     */
    public static double Nikuradse2Strickler(double ks) { // http://www.baw.de/vip/abteilungen/wbk/Publikationen/scn/sc1-99a/node21.htm
        return 25. / Math.pow(ks, 1. / 6.);
    }

    /**
     *
     * @param kst in m**1/3 / s
     * @return in m
     */
    public static double Strickler2Nikuradse(double kst) { // http://www.baw.de/vip/abteilungen/wbk/Publikationen/scn/sc1-99a/node21.htm
        return Math.pow(25. / kst, 6.);
    }

    /**
     * Naeherungsformeln von Nikuradse zur Schaetzung des dimensionslose
     * Reibungsfaktor ? im Darcy-Weisbach-Gesetz direkt aus der
     * absoluteRauheitshoehe Rz und dem hydraulischen Durchmesser D (depth) gilt
     * nur fuer glatte Oberflaechen
     *
     * @param Rz absoluteRauheitshoehe [m]
     * @param depth Wassertiefe [m]
     * @return dimensionslose Reibungsfaktor lambda im Darcy-Weisbach-Gesetz
     */
    public static double absoluteRauheitshoehe2DarcyWeisbachLambda_by_Nikuradse(double Rz, double depth) {
        final double nonZeroDepth = Math.max(1.E-10, depth);
        return 1. / sqr(0.85 * Math.log10(Rz / nonZeroDepth) + 1.74);
    }

    /**
     * Bestimmung des dimensionslose Reibungsfaktor lambda im
     * Darcy-Weisbach-Gesetz direkt aus der absoluteRauheitshoehe Rz und dem
     * hydraulischen Durchmesser D (depth)
     *
     * @param Rz absoluteRauheitshoehe [m]
     * @param cv [m/s]
     * @param depth Wassertiefe [m]
     * @return dimensionslose Reibungsfaktor lambda im Darcy-Weisbach-Gesetz
     */
    public static double absoluteRauheitshoehe2DarcyWeisbachLambda(double Rz, double cv, double depth) {
        final double nonZeroDepth = Math.max(1.E-10, depth);
        final double Re = getReynoldsNumber(cv, depth);
        double oneOverSqrtLambda = 1. / sqrt(absoluteRauheitshoehe2DarcyWeisbachLambda_by_Nikuradse(Rz, nonZeroDepth));
        boolean status;
        do {
            final double oldOneOverSqrtLambda = oneOverSqrtLambda;
            oneOverSqrtLambda = -2.0 * log10((Rz / nonZeroDepth) / 3.7 + 2.51 / Re * oldOneOverSqrtLambda);
            final double diff = oldOneOverSqrtLambda - oneOverSqrtLambda;
            System.out.println(diff);
            status = abs(diff) > 1.E-10;
        } while (status);

        return 1. / oneOverSqrtLambda;
    }

    /**
     * Bestimmung des dimensionslose Reibungsfaktor lambda im
     * Darcy-Weisbach-Gesetz direkt aus der absoluteRauheitshoehe Rz
     *
     * @param Rz absoluteRauheitshoehe [m]
     * @return dimensionslose Reibungsfaktor lambda im Darcy-Weisbach-Gesetz
     */
    public double getDarcyWeisbachLambdafromAbsoluteRoughnessHeight(double Rz) {
        return absoluteRauheitshoehe2DarcyWeisbachLambda(Rz, cv, totaldepth);
    }

    public static double DarcyWeisbachLambda2ManningStrickler(double lambda, double totalDepth) {
        final double nonZeroDepth = Math.max(1.E-10, totalDepth);
        final double nonZeroLambda = Math.max(1.E-10, lambda);
        return sqrt(8 * PhysicalParameters.G / nonZeroLambda / Math.cbrt(nonZeroDepth));
    }

    /**
     * calculate the dimensionless Darcy-Weisbach friction factor From the Chezy
     * coefficient according to Silberman et al.(1963)
     *
     * @param C
     * @return lambda
     */
    public static double Chezy2DarcyWeisbachLambda(double C) {
        return 8 * PhysicalParameters.G / C / C;
    }

    public static void main(String... args) {
        final double depth = 10.;
        final double d50 = 1.23E-3; // in [m] entspricht 0.5 * mittleren Rauheitshoehe
        final double Ra = 0.5 * d50;
        final double Rz = 6.4 * Ra;
//        System.out.println(DarcyWeisbachLambda2ManningStrickler(absoluteRauheitshoehe2DarcyWeisbachLambda(1.E-3, .1, depth), depth));
        System.out.println(absoluteRauheitsHoehe2Strickler(Rz, depth));
        System.out.println(Nikuradse2Strickler(3. * d50));
        System.out.println(Nikuradse2Strickler(3. * d50, depth));
    }

    /**
     * absoluter Rauheitshoehe Rz [m] nach Strickler-Beiwert k_ST [m^(1/3/s]
     * umrechnen in Anlehnung an DIN EN 752-4
     *
     * @param Rz absolute Rauheitshoehe [m]
     * @param depth Tiefe / im original hydraulischer Radius
     * @return Strickler-Beiwert [m^(1/3)/s] aus dem Inervall [1,Unendlich]
     */
    public static double absoluteRauheitsHoehe2Strickler(double Rz, double depth) {
        final double nonZeroDepth = Math.max(1.E-3, depth);
        final double nonZeroRz = Math.max(1.E-6, Rz);
        return Math.max(1., 17.72 / Math.pow(nonZeroDepth, 1. / 6.) * Math.log10(14.84 * nonZeroDepth / nonZeroRz));
    }

    /**
     * absoluteRauheitsbeiwert k_s [m] nach Strickler-Beiwert k_ST [m^(1/3/s]
     * umrechnen in Anlehnung an DIN EN 752-4
     *
     * @param k_s Nikuradse-Beiwert [m]
     * @param depth Tiefe / im original hydraulischer Radius
     * @return Strickler-Beiwert [m^(1/3)/s] aus dem Inervall [1,Unendlich]
     */
    /**
     * Umkehrung von Nikuradse2Strickler(k_s, depth): aequivalente Sandrauheit zu einem Strickler-Beiwert bei der
     * Wassertiefe depth (im Uebergangsbereich 0.1 m bis 0.5 m numerisch per Bisektion)
     *
     * @param kst   Strickler-Beiwert [m**1/3 / s]
     * @param depth Wassertiefe [m]
     * @return k_s [m]
     */
    public static double Strickler2Nikuradse(double kst, double depth) {
        if (depth < 0.1)
            return Strickler2Nikuradse(kst);
        if (depth < 0.5) { // Mischbereich: Nikuradse2Strickler(k_s, depth) faellt mit k_s -> Bisektion in ln(k_s)
            double lo = Math.log(1.E-6), hi = Math.log(1.E3);
            for (int i = 0; i < 50; i++) {
                final double mid = 0.5 * (lo + hi);
                if (Nikuradse2Strickler(Math.exp(mid), depth) > kst)
                    lo = mid;
                else
                    hi = mid;
            }
            return Math.exp(0.5 * (lo + hi));
        }
        return 14.84 * depth / Math.pow(10., kst * Math.pow(depth, 1. / 6.) / 17.72);
    }

    public static double Nikuradse2Strickler(double k_s, double depth) {
        final double nonZerok_s = Math.max(1.E-6, k_s); // 1 mym
        if(depth<0.1){
            return Nikuradse2Strickler(k_s);
        }else if(depth<0.5){
            double lambda = (0.5-depth)/0.4;
            return lambda * Nikuradse2Strickler(k_s) + (1-lambda) * Math.max(1., 17.72 / Math.pow(depth, 1. / 6.) * Math.log10(14.84 * depth / nonZerok_s));
        }
        return Math.max(1., 17.72 / Math.pow(depth, 1. / 6.) * Math.log10(14.84 * depth / nonZerok_s));
    }

    /**
     * absoluter Rauheitshoehe Rz [m] in absoluteRauheitsbeiwert k_s umrechnen
     *
     * @param Rz absolute Rauheitshoehe [m]
     * @param depth
     * @return absoluteRauheitsbeiwert [m]
     */
    public static double absoluteRauheitsHoehe2absoluteRauheitsbeiwert(double Rz, double depth) {
        final double nonZeroDepth = Math.max(1.E-10, depth);
        return Rz / nonZeroDepth;
    }

    public static double Nikuradse2Taylor(double ks, double depth) {
        return PhysicalParameters.G / sqr(18. * Math.log(12 * depth / ks));
    }

    public CurrentModel2DData() {
        super();
        id = SEARCH_MODEL_DATA;
    }

    /** Begrenzt die Geschwindigkeit auf |u| <= Fr_max * sqrt(g*h) mit
     *  Fr_max = wlambda * (1 + 2*min(1,h)). Oberhalb von WATT wie bisher, darunter stetig gegen 0.
     *  Projektion statt Daempfung: ein zweiter Aufruf aendert nichts (idempotent), das Ergebnis haengt also
     *  weder vom Zeitschritt noch von der Zahl der Aufrufe (setBottomLevel, Randglaettung) ab. */
    private void limitVelocity() {
        final double frMax = this.wlambda * (1. + 2. * Math.min(1., this.totaldepth)); // in 1m tiefem Wasser Froude-Zahl bis 3
        final double cv2max = frMax * frMax * PhysicalParameters.G * this.totaldepth;
        final double cv2 = this.u * this.u + this.v * this.v;
        if (cv2 > cv2max) {
            final double scale = Math.sqrt(cv2max / cv2);   // cv2 > cv2max >= 0, also keine Division durch 0
            this.u *= scale;
            this.v *= scale;
            this.cv = Math.sqrt(cv2max);
        } else {
            this.cv = Math.sqrt(cv2);
        }
        // cv immer konsistent zu u, v halten: alle Geschwindigkeitsaenderungen (Zeitschritt, Pfuetzen,
        // setBottomLevel aus dem Sedimentmodell) laufen ueber setWaterLevel -> limitVelocity
    }

    synchronized final void setWaterLevel_synchronized(double h) {  // synchronized notwendig in setBoundaryCondition, da beim glaetten der Wasserspiegellagen an Raendern auch benachbarte Knotenwerte veraendert werden
        if ((this.z + h) <= 0.) {
            this.eta = -this.z;
            this.cv = this.u = this.v = 0.;
            this.totaldepth = 0.;
            this.wlambda = 0;
            this.w1_lambda = 1.;
        } else {
            this.eta = h;
            this.totaldepth = this.z + this.eta;
            this.wlambda = Math.min(1., this.totaldepth / CurrentModel2D.WATT);
            this.w1_lambda = 1. - this.wlambda;
            // Froude-Begrenzung
            limitVelocity();
        }
    }

    public final void setWaterLevel(double h) {
        if ((this.z + h) <= 0.) {
            this.eta = -this.z;
            this.cv = this.u = this.v = 0.;
            this.totaldepth = 0.;
            this.wlambda = 0;
            this.w1_lambda = 1.;
        } else {
            this.eta = h;
            this.totaldepth = this.z + this.eta;
            this.wlambda = Math.min(1., this.totaldepth / CurrentModel2D.WATT);
            this.w1_lambda = 1. - this.wlambda;
            // Froude-Begrenzung
            limitVelocity();
        }
    }

    public final void setBottomLevel(double z) {
        this.z = z;
        this.setWaterLevel(this.eta);
    }

    public static double getReynoldsNumber(double cv, double totaldepth) {
        return PhysicalParameters.RHO_WATER_10 * cv * totaldepth / PhysicalParameters.DYNVISCOSITY_WATER;
    }

    public final double getReynoldsNumber() {
        return rho * cv * totaldepth / PhysicalParameters.DYNVISCOSITY_WATER;
    }

    public static double getWhiteColebrookCoeffizientfromMeanRoughnessHeight(double Ra, double cv, double totaldepth) {
        return 0.25 / sqr(Math.log10(Ra / 3.7 + 5.74 / Math.pow(getReynoldsNumber(cv, totaldepth), 0.9)));
    }

    public final double getWhiteColebrookCoeffizientfromMeanRoughnessHeight(double Ra) {
        return getWhiteColebrookCoeffizientfromMeanRoughnessHeight(Ra, cv, totaldepth);
    }

    public static double getWhiteColebrookCoeffizientfromAbsoluteRoughnessHeight(double Rz, double cv, double totaldepth) {
        return 2 * Math.log10(sqrt((Rz / 3.7) + 2.51 / sqrt(getReynoldsNumber(cv, totaldepth)))) - 2;
    }

    public double getWhiteColebrookCoeffizientfromAbsoluteRoughnessHeight(double Rz) {
        return getWhiteColebrookCoeffizientfromAbsoluteRoughnessHeight(Rz, cv, totaldepth);
    }

    public static double getWhiteColebrookCoeffizientfromAbsoluteRoughnessHeight_V2(double Rz, double cv, double totaldepth) {
        final double Re = getReynoldsNumber(cv, totaldepth);
        return 1. / sqrt(Re) * (1. / sqrt(Rz) + 2. / sqrt(Re));
    }

    public static double WhiteColebrookCoeffizient2ManningStrickler(double cf) {
        return 1. / cf / cf;
    }

    /**
     * Initialisiert die linken und rechten Nachbarknoten für die Outflow-Randbedingung.
     * Wird einmalig in genData() aufgerufen, um die Randkanten zu identifizieren.
     */
    public void initalizeOutflowBoundaryCondition(DOF dof) {
        FElement[] elements = dof.getFElements();
        Map<Integer, Integer> neighborCount = new HashMap<>();
        List<DOF> boundaryNeighbors = new ArrayList<>();

        // Zähle, wie oft jede Kante vorkommt (Randkanten haben Count == 1)
        for (FElement elem : elements) {
            if (!(elem instanceof FTriangle)) continue;
            FTriangle tri = (FTriangle) elem;
            int nodeIndex = -1;
            for (int i = 0; i < 3; i++) {
                if (tri.getDOF(i) == dof) {
                    nodeIndex = i;
                    break;
                }
            }
            if (nodeIndex != -1) {
                DOF n1 = tri.getDOF((nodeIndex + 1) % 3);
                DOF n2 = tri.getDOF((nodeIndex + 2) % 3);
                neighborCount.merge(n1.number, 1, Integer::sum);
                neighborCount.merge(n2.number, 1, Integer::sum);
            }
        }

        // Sammle Randnachbarn (Count == 1)
        for (FElement elem : elements) {
            if (!(elem instanceof FTriangle)) continue;
            FTriangle tri = (FTriangle) elem;
            int nodeIndex = -1;
            for (int i = 0; i < 3; i++) {
                if (tri.getDOF(i) == dof) {
                    nodeIndex = i;
                    break;
                }
            }
            if (nodeIndex != -1) {
                DOF n1 = tri.getDOF((nodeIndex + 1) % 3);
                DOF n2 = tri.getDOF((nodeIndex + 2) % 3);
                if (neighborCount.getOrDefault(n1.number, 0) == 1 && !boundaryNeighbors.contains(n1)) {
                    boundaryNeighbors.add(n1);
                }
                if (neighborCount.getOrDefault(n2.number, 0) == 1 && !boundaryNeighbors.contains(n2)) {
                    boundaryNeighbors.add(n2);
                }
            }
        }

        // Setze leftDof und rightDof (angenommen 2 Randnachbarn)
        if (boundaryNeighbors.size() == 2) {
            leftDof = boundaryNeighbors.get(0);
            rightDof = boundaryNeighbors.get(1);
        }

        // Berechne für jede Randkante den nach außen (vom Dof/Inneren des Elements weg)
        // gerichteten Normalenvektor. Das ist wichtig, denn die Orientierung hängt vom
        // zugehörigen Dreieck ab.
        dx1 = dy1 = dx2 = dy2 = 0.0;
        if (leftDof != null) {
            double[] n = computeOutwardNormal(dof, leftDof, elements);
            dx1 = n[0];
            dy1 = n[1];
        }
        if (rightDof != null) {
            double[] n = computeOutwardNormal(dof, rightDof, elements);
            dx2 = n[0];
            dy2 = n[1];
        }
    }

    /**
     * Berechnet den nach außen gerichteten Normalenvektor zur Kante (dof, neighbor).
     * Dabei wird das Dreieck gewählt, in dem die Kante Randkante ist (nur ein
     * angrenzendes Element) und der Außenvektor wird so gedreht, dass er vom
     * Dreieckszentrum weg zeigt.
     */
    private static double[] computeOutwardNormal(DOF dof, DOF neighbor, FElement[] elements) {
        // Finde das Dreieck, das die Kante (dof, neighbor) enthält.
        FTriangle edgeTri = null;
        for (FElement elem : elements) {
            if (!(elem instanceof FTriangle)) continue;
            FTriangle tri = (FTriangle) elem;
            boolean hasDof = false, hasNeighbor = false;
            for (int i = 0; i < 3; i++) {
                DOF d = tri.getDOF(i);
                if (d == dof) hasDof = true;
                if (d == neighbor) hasNeighbor = true;
            }
            if (hasDof && hasNeighbor) {
                edgeTri = tri;
                break;
            }
        }

        // Fallback: wenn kein passendes Dreieck gefunden wird, benutzen wir
        // die alte Heuristik (perpendicular zum Kantenvektor). Die Orientierung
        // ist dabei nicht garantiert.
        double ex = neighbor.x - dof.x;
        double ey = neighbor.y - dof.y;
        double nx = ey;
        double ny = -ex;

        if (edgeTri == null) {
            return normalize(nx, ny);
        }

        // Mittelpunkt der Kante
        double mx = (dof.x + neighbor.x) * 0.5;
        double my = (dof.y + neighbor.y) * 0.5;

        // Dreieckszentrum
        double cx = (edgeTri.getDOF(0).x + edgeTri.getDOF(1).x + edgeTri.getDOF(2).x) / 3.0;
        double cy = (edgeTri.getDOF(0).y + edgeTri.getDOF(1).y + edgeTri.getDOF(2).y) / 3.0;

        // Richtung vom Zentrum zur Kante => außen
        double vx = mx - cx;
        double vy = my - cy;

        // Normalrichtung so drehen, dass sie nach außen zeigt
        double dot = vx * nx + vy * ny;
        if (dot < 0) {
            nx = -nx;
            ny = -ny;
        }

        return normalize(nx, ny);
    }

    private static double[] normalize(double x, double y) {
        double len = Math.sqrt(x * x + y * y);
        if (len <= 0) return new double[] {0.0, 0.0};
        return new double[] {x / len, y / len};
    }

    /**
     * Beschränkt die Geschwindigkeit auf reine Ausströmung.
     * Wenn beide Skalarprodukte (v · richtung_zu_leftDof) und (v · richtung_zu_rightDof) >= 0 sind,
     * wird die Geschwindigkeit beibehalten. Nur wenn beide negativ sind (Rückströmung), wird sie auf 0 gesetzt;
     * ist genau eines negativ, bleibt sie unverändert.
     * Wird in jedem Zeitschritt in setBoundaryCondition() aufgerufen.
     */
    public void restrictVelocityToOutflowOnly() {
        if (leftDof == null || rightDof == null) return;

        // Skalarprodukte: Geschwindigkeit · Richtung zu Nachbar
        double dot1 = u * dx1 + v * dy1;  // v · (leftDof - dof)
        double dot2 = u * dx2 + v * dy2;  // v · (rightDof - dof)
        
        // Wenn beide Skalarprodukte negativ sind (Rückströmung), Geschwindigkeit auf 0 setzen
        if (dot1 < 0.0 && dot2 < 0.0) {
            synchronized (this) {
                u = 0.0;
                v = 0.0;
                cv = 0.0;
            }
        }
        // Ansonsten bleibt die Geschwindigkeit unverändert
    }
}
