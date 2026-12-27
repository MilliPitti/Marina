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
import de.smile.marina.MarinaXML;
import de.smile.marina.PhysicalParameters;
import de.smile.marina.fem.*;
import de.smile.marina.fem.model.ecological.SpartinaAlternifloraModel2DData;
import de.smile.marina.fem.model.ground.BathymetryData2D;
import de.smile.marina.fem.model.hydrodynamic.BoundaryCondition;
import de.smile.marina.fem.model.hydrodynamic.dim2.weirs.*;
import de.smile.marina.fem.model.meteorology.MeteorologyData2D;
import de.smile.marina.io.FileIO;
import de.smile.marina.io.SmileIO;
import de.smile.marina.io.TicadIO;
import de.smile.math.Function;
import de.smile.xml.marina.weirs.*;
import java.io.*;
import java.util.*;
import javax.xml.bind.*;

/**
 * The {@code CurrentModel2D} class extends {@link SurfaceWaterModel} to
 * simulate depth integrated current based on shallow water equations.
 * It manages the flow of water, incorporating factors such as bottom friction, wind stress,
 * and Coriolis force. This model uses finite element methods to solve the governing equations,
 * and it supports various boundary conditions and initial conditions.
 * 
 * @version 4.12.7
 * @author Peter Milbradt
 */
public class CurrentModel2D extends SurfaceWaterModel {
    CurrentModel2DData[] dof_data = null;
    Current2DElementData[] element_data = null;

    private DataOutputStream xf_os = null;

    private final CurrentDat currentdat;

    static final double BATTJESKOEFF = 0.3; // 0.1 - 0.3 Austauschkoeffizient infolge Wellenwirkung (Wellenbrechen oder Radiationstresses)

    /** Koeffizient der tiefengemittelten horizontalen Wirbelviskositaet nu_t = ELDERKOEFF * u* * h [-].
     *  kappa/6 ≈ 0.07 (Elder 1959) gilt nur fuer die vertikale Diffusion. Fuer die horizontale Viskositaet im
     *  tiefengemittelten Modell ist 0.3 ueblich.*/
    static final double ELDERKOEFF = 0.3;

    /** Referenzgefaelle [-] des Wasserspiegels fuer die Entkopplung des Massenaustauschs in teilnassen Elementen:
     *  bergauf gerichtete Transfers werden mit max(0, 1 - (deta/d)/DECOUPLING_SLOPE) gewichtet, ab diesem
     *  Gefaelle sind Quelle und Ziel vollstaendig entkoppelt. Natuerliche Gefaelle 1e-4..1e-3, Fronten 1e-2..1e-1. */
    static final double DECOUPLING_SLOPE = 0.05;

    private double previousTimeStep = 0.0; // Speichert den vorherigen Zeitschritt für das gesamte Modell

    /** Randknoten, deren Randbedingung Nachbarknoten liest oder schreibt (Wehr-Glaettung, Extrapolation) */
    private DOF[] coupledBoundaryDOFs = new DOF[0];
    /** Wehrknoten, Weir.getV liest die Nachbarknoten und setzt eta */
    private DOF[] weirDOFs = new DOF[0];
    /** Q-Steuerungen der Raender, jede Instanz einmal */
    private QSteuerung[] qBoundaries = new QSteuerung[0];

    protected static double speedUpFactor = 1.; 

    // Konstruktor
    public CurrentModel2D(FEDecomposition fe, CurrentDat currentdat) {
        System.out.println("CurrentModel2D initialization");
        this.referenceDate = currentdat.referenceDate;
        this.epsgCode = currentdat.epsgCode;
        fenet = fe;
        femodel = this;
        this.currentdat = currentdat;
        WATT = Math.max(0.01, currentdat.watt); // verhindert das jemand als Wattgrenze 0 angibt
        halfWATT = WATT / 2.;
        infiltrationRate = currentdat.infiltrationRate;
        speedUpFactor = currentdat.speedUp;

        dof_data = new CurrentModel2DData[fenet.getNumberofDOFs()];
        element_data = new Current2DElementData[fenet.getNumberofFElements()];

        setNumberOfThreads(currentdat.NumberOfThreads);

        readBoundCond(currentdat.rndwerteReader);

        bh.forEach((bcond) -> {
            inith.add(fenet.getDOF(bcond.pointnumber));
        });

        // DOFs initialisieren
        initialDOFs();

        initialElementModelData();

        generateClosedBoundCond();

        // Rauhigkeiten lesen
        if (currentdat.bottomFriction == CurrentDat.BottomFriction.ManningStrickler) {
            nikuradse = false;
            // read rauhigkeitsmodell // strickler-dat
            if (currentdat.strickler_name != null) {
                if (currentdat.stricklerFileType == SmileIO.MeshFileType.SystemDat) {
                    readStricklerCoeff(currentdat.strickler_name);
                }
                if (currentdat.stricklerFileType == SmileIO.MeshFileType.JanetBin) {
                    readStricklerCoeffFromJanetBin(currentdat.strickler_name);
                }
            }
        }
        if (currentdat.bottomFriction == CurrentDat.BottomFriction.Nikuradse) {
            nikuradse = true;
            // read rauhigkeitsmodell // nikuradse-dat in m
            if (currentdat.nikuradse_name != null) {
                if (currentdat.nikuradseFileType == SmileIO.MeshFileType.SystemDat) {
                    readNikuradseCoeff(currentdat.nikuradse_name);
                }
                if (currentdat.nikuradseFileType == SmileIO.MeshFileType.JanetBin) {
                    readNikuradseCoeffFromJanetBin(currentdat.nikuradse_name);
                }
            }
        }
        // Ende Rauhigkeiten lesen

        // read Weirs
        if (currentdat.weirsFileType == CurrentDat.WeirFileType.weirXML) {
            readWeirXML(currentdat.weirsFileName);
        }
        initializeWeirRoughness();
        initBoundaryConditionPhases();

        try {
            xf_os = new DataOutputStream(new FileOutputStream(currentdat.xferg_name));
            // Setzen der Ergebnismaske
            TicadIO.write_xf(xf_os, this);
        } catch (FileNotFoundException e) {
            System.out.println("The file " + currentdat.xferg_name + " cannot be opened");
            System.out.println(e.getMessage());
            throw new RuntimeException(e);
        }
    }

    /**
     * Initialisiert die Wasserspiegellage mit einem konstanten Wert.     *
     * @param initalWaterLevel Der konstante Wert fuer die Wasserspiegellage.
     */
    public void constantInitialWaterLevel(double initalWaterLevel) {
        System.out.println("\t Set initial value " + initalWaterLevel);

        for (int i = 0; i < fenet.getNumberofDOFs(); i++) {
            DOF dof = fenet.getDOF(i);
            SedimentModel2DData sedimentmodeldata = SedimentModel2DData.extract(dof);
            dof_data[i].z = (sedimentmodeldata != null) ? sedimentmodeldata.z : dof.z;
            // setzt eta, totaldepth, wlambda; trockene Knoten: eta = -z
            dof_data[i].setWaterLevel(initalWaterLevel);
        }
        setMaxTimeStep(estimateCourantTimeStepFromState());
    }

    /**
     * Read the start solution from file
     * 
     * @param currentergPath file with simulation results
     * @param record         record in the file
     * @param sysDatZ        is true if the z-Value of the Net is using else the
     *                       z-Value stored in the result file is used
     * @return the vector of start solution
     * @throws java.lang.Exception
     */
    @SuppressWarnings("unused")
    public void initialSolutionFromTicadErgFile(String currentergPath, int record, boolean sysDatZ)
            throws Exception {

        System.out.println("\tRead initial values from result file " + currentergPath);
        // erstes Durchscannen
        File sysergFile = new File(currentergPath);
        try (FileInputStream stream = new FileInputStream(sysergFile);
                DataInputStream inStream = new DataInputStream(stream)) {

            // Kommentar lesen, bis ASCII-Zeichen 7 kommt
            int c;
            do {
                c = inStream.readByte();
            } while (c != 7);
            // Ende Kommentar

            // Anzahl Elemente, Knoten und Rand lesen
            final int anzKnoten = inStream.readInt();
            if (fenet.getNumberofDOFs() != anzKnoten) {
                System.out.println("Die Datei mit den Startwerten hat andere Anzahl von Knoten");
                System.exit(1);
            }
            final int anzr = inStream.readInt();
            final int anzElemente = inStream.readInt();

            // Ueberlesen folgender Zeilen
            inStream.skip(9 * 4);

            // Ergebnismaske lesen und auswerten
            int ergMaske = inStream.readInt();
            int anzWerte = TicadIO.ergMaskeAuswerten(ergMaske);

            final boolean None_gesetzt = ((ergMaske & TicadIO.HRES_NONE) == TicadIO.HRES_NONE);
            final boolean Pos_gesetzt = ((ergMaske & TicadIO.HRES_POS) == TicadIO.HRES_POS);
            final boolean Z_gesetzt = ((ergMaske & TicadIO.HRES_Z) == TicadIO.HRES_Z);
            final boolean V_gesetzt = ((ergMaske & TicadIO.HRES_V) == TicadIO.HRES_V);
            final boolean Q_gesetzt = ((ergMaske & TicadIO.HRES_Q) == TicadIO.HRES_Q);
            final boolean H_gesetzt = ((ergMaske & TicadIO.HRES_H) == TicadIO.HRES_H);
            final boolean SALT_gesetzt = ((ergMaske & TicadIO.HRES_SALT) == TicadIO.HRES_SALT);
            final boolean EDDY_gesetzt = ((ergMaske & TicadIO.HRES_EDDY) == TicadIO.HRES_EDDY);
            final boolean SHEAR_gesetzt = ((ergMaske & TicadIO.HRES_SHEAR) == TicadIO.HRES_SHEAR);
            final boolean V_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_V_SCAL) == TicadIO.HRES_V_SCAL);
            final boolean Q_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_Q_SCAL) == TicadIO.HRES_Q_SCAL);
            final boolean AH_gesetzt = ((ergMaske & TicadIO.HRES_AH) == TicadIO.HRES_AH);

            inStream.readInt();

            // Elemente, Rand und Knoten Ueberlesen
            inStream.skip((anzElemente * 4 + anzr + 3 * anzKnoten) * 4); // 4 Bytes je float und int

            // bis zum record-Satz springen
            inStream.skip((4L + anzKnoten * anzWerte * 4) * record);

            float t = inStream.readFloat();
            for (int i = 0; i < fenet.getNumberofDOFs(); i++) {
                if (None_gesetzt) {
                    inStream.skip(4);
                }

                if (Pos_gesetzt) {
                    inStream.skip(8); // HRES_POS: 2 float (x, y)
                }

                if (Z_gesetzt) {
                    if (sysDatZ) {
                        inStream.skip(4);
                        dof_data[i].z = fenet.getDOF(i).z;
                    } else
                        dof_data[i].z = inStream.readFloat();
                }

                if (V_gesetzt) {
                    dof_data[i].u = inStream.readFloat();
                    dof_data[i].v = inStream.readFloat();
                    dof_data[i].cv = Math.sqrt(dof_data[i].u*dof_data[i].u + dof_data[i].v*dof_data[i].v);
                }

                if (Q_gesetzt) {
                    inStream.skip(8);
                }

                if (H_gesetzt) {
                    dof_data[i].setWaterLevel(inStream.readFloat());
                }

                if (SALT_gesetzt) {
                    inStream.skip(4);
                }

                if (EDDY_gesetzt) {
                    inStream.skip(4);
                }

                if (SHEAR_gesetzt) {
                    dof_data[i].tauBx = inStream.readFloat();
                    dof_data[i].tauBy = inStream.readFloat();
                }

                if (V_SCAL_gesetzt) {
                    inStream.skip(4);
                }

                if (Q_SCAL_gesetzt) {
                    inStream.skip(4);
                }

                if (AH_gesetzt) {
                    inStream.skip(4);
                }
            }
        }
        setMaxTimeStep(estimateCourantTimeStepFromState());
    }

    /**
     * the method initialSolution compute a startsolution
     * 
     * @param time the time to generate a initial solution
     * @return
     */
    public void initialSolution(double time) {
        this.time = time;

        System.out.println("\tinterpolating initial water level");

        initalSolutionLoop[] iloop = new initalSolutionLoop[numberOfThreads];
        int anzdofs = fenet.getNumberofDOFs();
        for (int ii = 0; ii < numberOfThreads; ii++) {
            iloop[ii] = new initalSolutionLoop(anzdofs * ii / numberOfThreads, anzdofs * (ii + 1) / numberOfThreads,
                    time);
            iloop[ii].start();
        }
        for (int ii = 0; ii < numberOfThreads; ii++) {
            try {
                iloop[ii].join();
            } catch (InterruptedException e) {
            }
        }

        inith = null;
        // Courant-Schritt bereits aus dem Initialzustand abschaetzen
        setMaxTimeStep(estimateCourantTimeStepFromState());
    }

    private double estimateCourantTimeStepFromState() {
        double tsMin = Double.MAX_VALUE;

        for (FElement element : fenet.getFElements()) {
            final FTriangle ele = (FTriangle) element;
            final DOF[] dofs = ele.getDOFs();

            double uMean = 0.;
            double vMean = 0.;
            double depthMean = 0.;
            for (int j = 0; j < 3; j++) {
                final CurrentModel2DData cmd = dof_data[dofs[j].number];
                uMean += cmd.u / 3.;
                vMean += cmd.v / 3.;
                depthMean += cmd.totaldepth / 3.;
            }

            final double c0 = Math.sqrt(PhysicalParameters.G * Math.max(WATT, depthMean));
            final double operatorNormX = c0 + Math.abs(uMean);
            final double operatorNormY = c0 + Math.abs(vMean);
            final double operatorNorm = Math.sqrt(operatorNormX * operatorNormX + operatorNormY * operatorNormY);

            final double elementSize = ele.minHight;
            final double ts = 0.5 * elementSize / operatorNorm;
            if (Double.isFinite(ts) && ts > 0.) {
                tsMin = Math.min(tsMin, ts);
            }
        }

        return tsMin < Double.MAX_VALUE ? tsMin : INITIAL_MAX_TIMESTEP;
    }

    private void initializeWeirRoughness() {
        for (DOF dof : fenet.getDOFs()) {
            final CurrentModel2DData cmd = dof_data[dof.number];
            if (cmd.bWeir != null) {
                for (FElement element : dof.getFElements()) {
            final FTriangle ele = (FTriangle) element;
            final DOF[] dofs = ele.getDOFs();
            final Current2DElementData eleCurrentData = element_data[ele.number];

                    // Wir muessen über alle Knoten des Elements iterieren, um Konsistenz zu gewaehrleisten
                    // (Anlog zur urspruenglichen Logik innerhalb der Elementschleife)
                    eleCurrentData.meanStricklerCoefficient = 20.;
                    for (int j = 0; j < 3; j++) {
                        CurrentModel2DData nodeCmd = dof_data[dofs[j].number];
                        nodeCmd.kst = 20.;
                        nodeCmd.ks = CurrentModel2DData.Strickler2Nikuradse(20.); // in m
                    }
                }
            }
        }
    }

    private class initalSolutionLoop extends Thread {

        int lo, hi;
        double time;

        initalSolutionLoop(int lo, int hi, double time) {
            this.lo = lo;
            this.hi = hi;
            this.time = time;
        }

        @Override
        public void run() {
            for (int ii = lo; ii < hi; ii++) {
                DOF dof = fenet.getDOF(ii);
                int i = dof.number;
                CurrentModel2DData currentmodeldata = dof_data[i];

                final SedimentModel2DData sedimentmodeldata = SedimentModel2DData.extract(dof);
                if (sedimentmodeldata == null) {
                    currentmodeldata.z = dof.z;
                } else {
                    currentmodeldata.z = sedimentmodeldata.z;
                }

                currentmodeldata.setWaterLevel(initialH(dof, time));

                currentmodeldata.u = 0.;
                currentmodeldata.v = 0.;
            }
        }
    }

    // ----------------------------------------------------------------------
    // initialH
    // ----------------------------------------------------------------------
    private double initialH(DOF dof, double time) {
        double h = 0., R = 0., d;
        CurrentModel2DData currentdata = dof_data[dof.number];
        if (currentdata.bh != null) {
            h = currentdata.bh.getValue(time);
        } else {
            for (DOF ndof : inith) {
                CurrentModel2DData current = dof_data[ndof.number];
                if ((dof != ndof) && (current.bh != null)) {
                    d = dof.distance(ndof);
                    h += current.bh.getValue(time) / d;
                    R += 1. / d;
                }
            }
            if (R != 0.) {
                h /= R;
            } else {
                h = 0.;
            }
        }
        return h;
    }

    public void initialHfromSysDat(String systemDatPath, double time) throws Exception {
        this.time = time;

        try {
            InputStream is = new FileInputStream(systemDatPath);
            try (BufferedReader r = new BufferedReader(new InputStreamReader(is))) {
                StreamTokenizer st = new StreamTokenizer(r);
                st.eolIsSignificant(true);
                st.commentChar('C');

                final int anzr = TicadIO.NextInt(st);
                final int anzi = TicadIO.NextInt(st);
                final int anzk = anzr + anzi;
                double value;
                if (anzk == fenet.getNumberofDOFs()) {
                    System.out.println("\tRead initial waterlevel (in Ticad-SysDat-Format): " + systemDatPath);
                    for (int j = 0; j < anzk; j++) {
                        int nr = TicadIO.NextInt(st);
                        TicadIO.NextDouble(st);
                        TicadIO.NextDouble(st);
                        value = TicadIO.NextDouble(st); // -> eta

                        DOF dof = fenet.getDOF(nr);
                        double depth;
                        final SedimentModel2DData sedimentmodeldata = SedimentModel2DData.extract(dof);
                        if (sedimentmodeldata == null) {
                            depth = dof.z;
                        } else {
                            depth = sedimentmodeldata.z;
                        }

                        CurrentModel2DData currentmodeldata = dof_data[nr];
                        currentmodeldata.z = depth;

                        currentmodeldata.setWaterLevel(value);

                        currentmodeldata.u = 0.;
                        currentmodeldata.v = 0.;

                    }
                } else {
                    System.out.println("\t different number of nodes");

                }
            }

        } catch (IOException e) {
            System.out.println("\t cannot open file: " + systemDatPath);
        }

        inith = null;
        setMaxTimeStep(estimateCourantTimeStepFromState());
    }

    @SuppressWarnings("unused")
    public void initialHfromJanetBin(String filename, double time) {
        this.time = time;

        int anzAttributes = 0;
        double value;
        int nr;
        short status, kennung;
        int anzPolys, anzEdges, anzPoints = 0, pointsize, trisize, swapMode;
        short sets;
        boolean active, protectBorder, protectConstraints, noPolygon, inPolygon, makeHoles, processFlagsActive;
        boolean noZoom, inZoom, noActive, processActive, processSelected, inPolygonProp, inZoomProp, protectInnerPoints;
        boolean noSelected, closed;
        boolean read_status_byte = false;

        FileIO bin_in = new FileIO();

        try {
            bin_in.fopenbinary(filename, FileIO.input);

            // Netz aus einer Binaerdatei lesen

            // Version auslesen
            float version = bin_in.fbinreadfloat();
            if (version < 1.5f) {
                throw new Exception("Deprecated version of Janet-Binary-Format, version found: " + version
                        + ", current version: 1.8");
            }

            if (version < 1.79) {
                read_status_byte = true;
            }

            System.out.println("\tRead Waterlevel (in Janet-Binary-Format):  " + filename);

            // zunaechst den FileHeader lesen
            boolean writePointNumbers = bin_in.fbinreadboolean();
            boolean writePointAttributes = bin_in.fbinreadboolean();
            anzAttributes = bin_in.fbinreadint();
            boolean writePointStatus = bin_in.fbinreadboolean();
            boolean writeConstraintPolygons = bin_in.fbinreadboolean();
            boolean writeConstraintEdges = bin_in.fbinreadboolean();
            boolean writeElements = bin_in.fbinreadboolean();
            boolean writeElementNumbers = bin_in.fbinreadboolean();
            boolean writeElementKennung = bin_in.fbinreadboolean();
            boolean writeAlphaTestRadius = bin_in.fbinreadboolean();

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitetr mit diskreten Kantentiefen vor??
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers) {
                        nr = bin_in.fbinreadint();
                    } else {
                        nr = i;
                    }

                    // x,y,kst lesen
                    bin_in.fbinreaddouble();
                    bin_in.fbinreaddouble();
                    value = bin_in.fbinreaddouble();

                    DOF dof = fenet.getDOF(nr);
                    double depth;
                    final SedimentModel2DData sedimentmodeldata = SedimentModel2DData.extract(dof);
                    if (sedimentmodeldata == null) {
                        depth = dof.z;
                    } else {
                        depth = sedimentmodeldata.z;
                    }

                    CurrentModel2DData currentmodeldata = dof_data[nr];
                    currentmodeldata.z = depth;

                    currentmodeldata.setWaterLevel(value);

                    currentmodeldata.u = 0.;
                    currentmodeldata.v = 0.;

                    // Status-Flag lesen
                    if (writePointStatus) {
                        bin_in.fbinreadshort();
                    }

                }
            } else {
                System.out.println("system and waterlevel.jbf different number of nodes");
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen");
            System.exit(1);
        }

        inith = null;
        setMaxTimeStep(estimateCourantTimeStepFromState());
    }
    /**
     * FEM-Approximation for a FElement (FTriangle)
     * 
     * @param element FElement (FTriangle)
     * @return timeStep
     */
    @Override
    public final double ElementApproximation(FElement element) {

        double timeStep = Double.MAX_VALUE;

        final FTriangle ele = (FTriangle) element;
        final DOF[] dofs = element.getDOFs();
        final Current2DElementData eleCurrentData = element_data[ele.number];
        // ===== Einmaliges Vorladen der drei Knoten-Datenobjekte =====
        final CurrentModel2DData cmd0 = dof_data[dofs[0].number];
        final CurrentModel2DData cmd1 = dof_data[dofs[1].number];
        final CurrentModel2DData cmd2 = dof_data[dofs[2].number];
        final CurrentModel2DData[] cmds = {cmd0, cmd1, cmd2};
        // ============================================================
        final SedimentElementData eleSedimentData = SedimentElementData.extract(ele);

        eleCurrentData.deepestTotalDepth = 0.;
        eleCurrentData.iwatt = 0;
        int dry = 0;

        eleCurrentData.wlambda = 1;

        for (int j = 0; j < 3; j++) {
            final CurrentModel2DData cmd = cmds[j];
            final double totaldepth = cmd.totaldepth;

            if (totaldepth < WATT) {
                eleCurrentData.iwatt++;
                eleCurrentData.wlambda *= cmd.wlambda;
                if (totaldepth < halfWATT) {
                    dry++;
                }
            }
        }

        if (dry == 3) { // element is totaly dry

            eleCurrentData.isDry = true;

            for (int j = 0; j < 3; j++) {
                final CurrentModel2DData cmd = cmds[j];
                final double w1_lambda = 1. - cmd.totaldepth / halfWATT;
                synchronized (cmd) {
                    // kuenstliches Verdunstung [m/s] auf trockenen Elementen: baut Restfilme h < halfWATT ab, die ohne Nachbarn
                    // mit Wasser sonst stehen bleiben (5e-8 m/s = 0.18 mm/h, Groessenordnung der Verdunstung an Sommertagen). Flaechenanteil ele.area/3 wie bei den uebrigen
                    // reta-Beitraegen, reta wird im Zeitschritt durch lumpedMass = Summe(area/3) geteilt.
                    cmd.reta -= 5.E-8 * w1_lambda * ele.area / 3.;
                }
            }

        } else {

            eleCurrentData.isDry = false;

            final double[][] koeffmat = ele.getkoeffmat();

            final double[] terms_u = new double[3];
            final double[] terms_v = new double[3];
            final double[] terms_eta = new double[3];

            double u_mean = 0.;
            double v_mean = 0.;
            double depth_mean = 0.;

            double udx = 0.;
            double udy = 0.;
            double vdx = 0.;
            double vdy = 0.;
            double detadx = 0.;
            double detady = 0.;

            double rhodx = 0.;
            double rhody = 0.;

            // Wave relevant parameter
            double dsxxdx = 0.;
            double dsxydx = 0.;
            double dsxydy = 0.;
            double dsyydy = 0.;
            double wavebreaking = 0.;
            double depthdx = 0.;
            double depthdy = 0.;
            // Divergenzanteile der benetzungsgewichteten Geschwindigkeit wlambda*u, nur fuer die Kontinuitaet
            double uwdx = 0.;
            double vwdy = 0.;
            double elementsize = ele.maxEdgeLength;
            boolean indicator = false;
            // compute element derivations
            for (int j = 0; j < 3; j++) {
                final DOF dof = dofs[j];
                final CurrentModel2DData cmd = cmds[j];

                rhodx += cmd.rho * koeffmat[j][1];
                rhody += cmd.rho * koeffmat[j][2];

                u_mean += cmd.u / 3.;
                v_mean += cmd.v / 3.;
                depth_mean += cmd.totaldepth / 3.;
                eleCurrentData.deepestTotalDepth = (eleCurrentData.deepestTotalDepth > cmd.totaldepth)
                        ? eleCurrentData.deepestTotalDepth
                        : cmd.totaldepth;// max(eleCurrentData.deepestTotalDepth, cmd.totaldepth);

                udx += cmd.u * koeffmat[j][1];
                udy += cmd.u * koeffmat[j][2];

                vdx += cmd.v * koeffmat[j][1];
                vdy += cmd.v * koeffmat[j][2];

                uwdx += cmd.wlambda * cmd.u * koeffmat[j][1];
                vwdy += cmd.wlambda * cmd.v * koeffmat[j][2];

                detadx += cmd.eta * koeffmat[j][1];
                detady += cmd.eta * koeffmat[j][2];
                depthdx += cmd.totaldepth * koeffmat[j][1];
                depthdy += cmd.totaldepth * koeffmat[j][2];

                final WaveHYPModel2DData wave = WaveHYPModel2DData.extract(dof);
                if (wave != null) {
                    dsxxdx += wave.sxx * cmd.rho * PhysicalParameters.G * wave.wa * koeffmat[j][1];
                    dsxydx += wave.sxy * cmd.rho * PhysicalParameters.G * wave.wa * koeffmat[j][1];
                    dsxydy += wave.sxy * cmd.rho * PhysicalParameters.G * wave.wa * koeffmat[j][2];
                    dsyydy += wave.syy * cmd.rho * PhysicalParameters.G * wave.wa * koeffmat[j][2];
                    if (j == 0)
                        wavebreaking = wave.epsilon_b;
                    else
                        wavebreaking = (wavebreaking > wave.epsilon_b) ? wavebreaking : wave.epsilon_b; // max(wavebreaking,wave.epsilon_b);
                }

                if (cmd.cv > FTriangle.minV) {
                    elementsize = Math.min(ele.getVectorSize(cmd.u, cmd.v), elementsize);
                    indicator = true;
                }
            }
            if (!indicator)
                elementsize = ele.minHight;
            eleCurrentData.elementsize = elementsize;

            if (ele.getKennung() != 0) { // mind. eine Kante ist geschlossenen, dann keine welleninduzierte Kraefte
                dsxxdx = 0.;
                dsxydx = 0.;
                dsxydy = 0.;
                dsyydy = 0.;
            }

            // update elementdata for currentmodel2d
            eleCurrentData.dudx = udx;
            eleCurrentData.dudy = udy;
            eleCurrentData.dvdx = vdx;
            eleCurrentData.dvdy = vdy;

            eleCurrentData.u_mean = u_mean;
            eleCurrentData.v_mean = v_mean;
            eleCurrentData.depth_mean = depth_mean;

            double flood = 1.;

            if (eleCurrentData.iwatt != 0) {

                flood = 0.;

                detadx = 0.;
                detady = 0.;

                switch (eleCurrentData.iwatt) {
                    case 1:
                        for (int j = 0; j < 3; j++) {
                            if (cmds[j].totaldepth >= WATT) {
                                detadx += cmds[j].eta * koeffmat[j][1];
                                detady += cmds[j].eta * koeffmat[j][2];
                            } else {
                                if ((cmds[j].eta < cmds[(j + 1) % 3].eta)
                                        || (cmds[j].eta < cmds[(j + 2) % 3].eta)) {
                                    detadx += cmds[j].eta * koeffmat[j][1];
                                    detady += cmds[j].eta * koeffmat[j][2];
                                    flood = Math.min(1., Math.max(cmds[(j + 1) % 3].eta - cmds[j].eta,
                                            cmds[(j + 2) % 3].eta - cmds[j].eta) / WATT);
                                } else {
                                    detadx += (cmds[j].w1_lambda * 0.5 * (cmds[(j + 1) % 3].eta + cmds[(j + 2) % 3].eta)
                                            + cmds[j].wlambda * cmds[j].eta) * koeffmat[j][1];
                                    detady += (cmds[j].w1_lambda * 0.5 * (cmds[(j + 1) % 3].eta + cmds[(j + 2) % 3].eta)
                                            + cmds[j].wlambda * cmds[j].eta) * koeffmat[j][2];
                                }
                            }
                        }
                        break;

                    case 2:
                        for (int j = 0; j < 3; j++) {
                            if (cmds[j].totaldepth >= WATT) {
                                detadx += cmds[j].eta * koeffmat[j][1];
                                detady += cmds[j].eta * koeffmat[j][2];


                                if (cmds[j].eta > cmds[(j + 1) % 3].eta) {
                                    detadx += cmds[(j + 1) % 3].eta * koeffmat[(j + 1) % 3][1];
                                    detady += cmds[(j + 1) % 3].eta * koeffmat[(j + 1) % 3][2];
                                    flood = Math.min(1., (cmds[j].eta - cmds[(j + 1) % 3].eta) / WATT);
                                } else {
                                    detadx += (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta) * koeffmat[(j + 1) % 3][1];
                                    detady += (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta) * koeffmat[(j + 1) % 3][2];
                                }

                                if (cmds[j].eta > cmds[(j + 2) % 3].eta) {
                                    detadx += cmds[(j + 2) % 3].eta * koeffmat[(j + 2) % 3][1];
                                    detady += cmds[(j + 2) % 3].eta * koeffmat[(j + 2) % 3][2];
                                    flood = Math.min(1.,
                                            Math.max(flood, (cmds[j].eta - cmds[(j + 2) % 3].eta) / WATT));
                                } else {
                                    detadx += (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta) * koeffmat[(j + 2) % 3][1];
                                    detady += (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta) * koeffmat[(j + 2) % 3][2];
                                }
                                break;
                            }
                        }
                        break;

                    case 3:
                        double dmax = cmds[0].totaldepth;
                        int j = 0;
                        if (cmds[1].totaldepth > dmax) {
                            j = 1;
                            dmax = cmds[1].totaldepth;
                        }
                        if (cmds[2].totaldepth > dmax) {
                            j = 2;
                            /* dmax = cmds[2].totaldepth; **unnoetig** */}
                        /* Knoten j hat groeszte Wassertiefe */
                        detadx += cmds[j].eta * koeffmat[j][1];
                        detady += cmds[j].eta * koeffmat[j][2];


                        if (cmds[j].eta > cmds[(j + 1) % 3].eta) {
                            detadx += (cmds[j].wlambda * cmds[(j + 1) % 3].eta
                                    + cmds[j].w1_lambda * (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta))
                                    * koeffmat[(j + 1) % 3][1];
                            detady += (cmds[j].wlambda * cmds[(j + 1) % 3].eta
                                    + cmds[j].w1_lambda * (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta))
                                    * koeffmat[(j + 1) % 3][2];
                            flood = Math.min(1.,
                                    cmds[j].wlambda * (cmds[j].eta - cmds[(j + 1) % 3].eta) / WATT);
                        } else {
                            detadx += (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                    + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta) * koeffmat[(j + 1) % 3][1];
                            detady += (cmds[(j + 1) % 3].w1_lambda * cmds[j].eta
                                    + cmds[(j + 1) % 3].wlambda * cmds[(j + 1) % 3].eta) * koeffmat[(j + 1) % 3][2];
                        }

                        if (cmds[j].eta > cmds[(j + 2) % 3].eta) {
                            detadx += (cmds[j].wlambda * cmds[(j + 2) % 3].eta
                                    + cmds[j].w1_lambda * (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta))
                                    * koeffmat[(j + 2) % 3][1];
                            detady += (cmds[j].wlambda * cmds[(j + 2) % 3].eta
                                    + cmds[j].w1_lambda * (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                            + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta))
                                    * koeffmat[(j + 2) % 3][2];
                            flood = Math.min(1., Math.max(flood,
                                    cmds[j].wlambda * (cmds[j].eta - cmds[(j + 2) % 3].eta) / WATT));
                        } else {
                            detadx += (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                    + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta) * koeffmat[(j + 2) % 3][1];
                            detady += (cmds[(j + 2) % 3].w1_lambda * cmds[j].eta
                                    + cmds[(j + 2) % 3].wlambda * cmds[(j + 2) % 3].eta) * koeffmat[(j + 2) % 3][2];
                        }
                        break;
                }

                dsxxdx = 0.;
                dsxydx = 0.;
                dsxydy = 0.;
                dsyydy = 0.;

            }

            final double dzdx = (eleSedimentData != null) ? eleSedimentData.dzdx : ele.dzdx;
            final double dzdy = (eleSedimentData != null) ? eleSedimentData.dzdy : ele.dzdy;

            // eddy viscosity
            // -----------------------------------------
            // konstant
            double astx = PhysicalParameters.KINVISCOSITY_WATER;
            // Smagorinsky-Ansatz, hier mit C_s = 0.05 (in der Literatur 0.1 bis 0.2)
            final double Cs = 0.1 / 2.; // Smagorinsky Konstante
            astx += (Cs * elementsize) * (Cs * elementsize)
                    * Math.sqrt(2. * udx * udx + (udy + vdx) * (udy + vdx) + 2. * vdy * vdy);

            // Battjes-Ansatz turbulence by wavebreaking
            if (wavebreaking > 0.)
                astx += BATTJESKOEFF * depth_mean * Math.cbrt(wavebreaking / PhysicalParameters.RHO_WATER);
            // wave induced turbulence by Radiation-Stresses: u*_w = sqrt(|div S|/rho), nu = c * h * u*_w
            astx += BATTJESKOEFF * depth_mean * Math.sqrt(Math.hypot(dsxxdx + dsxydy, dsxydx + dsyydy) / PhysicalParameters.RHO_WATER);

            // Elder-Anteil nu_t = ELDERKOEFF * u* * h, u* aus der Strickler-Bodenschubspannung
            // u* = |u| * sqrt(g) / (kst * h^(1/6))
            final double u_star = Math.sqrt(u_mean*u_mean + v_mean*v_mean) * PhysicalParameters.sqrtG /
                    (eleCurrentData.meanStricklerCoefficient * Math.pow(depth_mean, 1.0 / 6.0));
            final double nu_elder = ELDERKOEFF * u_star * depth_mean;

            double asty = astx;
            astx += nu_elder/(1+Math.abs(dzdx));
            asty += nu_elder/(1+Math.abs(dzdy));

            eleCurrentData.asty = asty;
            eleCurrentData.astx = astx;

            if (eleCurrentData.withWeir) {
                int iUnderFlowTopoWeir = 0;
                for (int j = 0; j < 3; j++) {
                    if (cmds[j].bWeir != null) {
                        if ((cmds[j].bWeir instanceof BroadCrestedWeir)
                                && !(cmds[j].bWeir instanceof BroadCrestedTopoWeir)) {
                            if ((((BroadCrestedWeir) cmds[j].bWeir).getCrestLevel()
                                    + cmds[j].eta) <= (-WATT)) {
                                detadx = 0.;
                                detady = 0.;
                            } else {
                                double factor = Math.min(1.,
                                        (((BroadCrestedWeir) cmds[j].bWeir).getCrestLevel() + cmds[j].eta
                                                + WATT) / 6. / WATT);
                                detadx *= factor;
                                detady *= factor;
                            }
                        }
                        if (cmds[j].bWeir instanceof NeedleWeir needleWeir) {
                            double factor = needleWeir.getOpening();
                            detadx *= factor;
                            detady *= factor;
                        }
                        if (cmds[j].bWeir instanceof UnderFlowWeir underFlowWeir) {
                            if (cmds[j].bWeir instanceof UnderFlowTopoWeir underFlowTopoWeir) {
                                if (cmds[j].eta + underFlowTopoWeir.getSluiceLevel() >= (-WATT)) {
                                    astx += Math
                                            .abs(Math.sqrt((detadx - cmds[j].dhdx)*(detadx - cmds[j].dhdx) + (detady - cmds[j].dhdy)*(detady - cmds[j].dhdy)));
                                    if (iUnderFlowTopoWeir == 0) {
                                        detadx = cmds[j].dhdx;
                                        detady = cmds[j].dhdy;
                                        iUnderFlowTopoWeir++;
                                    } else {
                                        detadx = 0.5 * (detadx + cmds[j].dhdx);
                                        detady = 0.5 * (detady + cmds[j].dhdy);
                                        iUnderFlowTopoWeir++;
                                    }
                                }
                            } else {
                                if (cmds[j].eta + underFlowWeir.getSluiceLevel() >= (-WATT)) {
                                    double factor = Math.min(1.,
                                            Math.max(0., cmds[j].z - underFlowWeir.getSluiceLevel())
                                                    / Math.max(WATT, cmds[j].totaldepth));
                                    detadx *= factor;
                                    detady *= factor;
                                }
                            }
                        }
                    }
                }
            }

            eleCurrentData.dhdx = detadx;
            eleCurrentData.dhdy = detady;

            eleCurrentData.ddepthdx = depthdx;
            eleCurrentData.ddepthdy = depthdy;

            double cureq1_mean = 0.;
            double cureq2_mean = 0.;
            double cureq3_mean = 0.;

            // Elementfehler der Kontigleichung berechnen
            for (int j = 0; j < 3; j++) {
                final CurrentModel2DData cmd = cmds[j];
                // Kontinuitaet mit der benetzungsgewichteten Geschwindigkeit uw = wlambda*u als Knotenfeld in BEIDEN
                // Anteilen der Produktform. Die Elementsumme ist dann exakt das Integral von div(h*uw), die
                // Kantenfluesse heben sich zwischen Nachbarelementen auf -> massenerhaltend. Ein duenner, schneller
                // Film am Grabenrand erzeugt so keinen ueberhoehten Kantenfluss h_mittel*u_mittel mehr.
                // Nur einen Anteil zu wichten ist nicht konservativ.
                final double uw = cmd.wlambda * cmd.u;
                final double vw = cmd.wlambda * cmd.v;
                terms_eta[j] = cmd.totaldepth * (uwdx + vwdy) + (uw * depthdx + vw * depthdy);
                // terms_eta[j] = cmd.totaldepth * (udx + vdy) + (cmd.u * depthdx + cmd.v * depthdy);
                // Knotenbeitrag zum Elementfehler mit der Benetzung max(flood, wlambda) gewichtet.
                cureq1_mean += 1. / 3. * (cmd.detadt + terms_eta[j]) * (flood > cmd.wlambda ? flood : cmd.wlambda);
            }

            // Residuum der Kontigleichung fuer Folgemodelle bereitstellen (Sekundaerstroemung im SedimentModel2D)
            eleCurrentData.cureq1_mean = cureq1_mean;

            for (int j = 0; j < 3; j++) {
                final CurrentModel2DData cmd = cmds[j];
                final double wlambda = (flood > cmd.wlambda ? flood : cmd.wlambda);
                final double nonZeroTotalDepth = ((cmd.totaldepth < WATT) ? WATT : cmd.totaldepth);

                // Impulsgleichung x
                terms_u[j] =
                        // Druckterm
                        PhysicalParameters.G * detadx
                                // density term
                                + 0.5 * PhysicalParameters.G * rhodx * cmd.totaldepth / cmd.rho * wlambda
                                // Advektionsterme
                                + (cmd.u * udx + cmd.v * udy)
                                // Coriolis
                                - cmd.v * Coriolis
                                // bottom friction, der Term Math.sqrt(1 + dzdx*dzdx + dzdy*dzdy) beruecksichtigt die Oberflaechenvergroeßerung des geneigten Bodens bzgl. der ebenen Elementausdehnung
                                + cmd.bottomFrictionCoefficient * cmd.u * Math.sqrt(1 + dzdx*dzdx + dzdy*dzdy) / nonZeroTotalDepth
                                // wind
                                - cmd.tau_windx / cmd.rho / nonZeroTotalDepth * cmd.wlambda
                                // Radiationstresses
                                + (dsxxdx + dsxydy) / cmd.rho / nonZeroTotalDepth * cmd.wlambda
                                // KopplungsTerm aus der Herleitung der Formulierung von q -> v
                                + cmd.u / nonZeroTotalDepth * cureq1_mean * wlambda // Verbesserung in der Dammbruchsimulation / wlamda scaled nonZeroTotalDepth against Null, if the node dries out // Peter 06.03.26 Vorzeichen gedreht
                ;
                cureq2_mean += 1. / 3. * (cmd.dudt + terms_u[j]);

                // Impulsgleichung y
                terms_v[j] =
                        // Druckter
                        PhysicalParameters.G * detady 
                                // density term
                                + 0.5 * PhysicalParameters.G * rhody * cmd.totaldepth / cmd.rho * wlambda
                                // Advektionsterme
                                + (cmd.u * vdx + cmd.v * vdy)
                                // Coriolis
                                + cmd.u * Coriolis
                                // bottom friction, der Term Math.sqrt(1 + dzdx*dzdx + dzdy*dzdy) beruecksichtigt die Oberflaechenvergroeßerung des geneigten Bodens bzgl. der ebenen Elementausdehnung
                                + cmd.bottomFrictionCoefficient * cmd.v * Math.sqrt(1 + dzdx*dzdx + dzdy*dzdy) / nonZeroTotalDepth
                                // wind
                                - cmd.tau_windy / cmd.rho / nonZeroTotalDepth * cmd.wlambda
                                // Radiationstresses
                                + (dsxydx + dsyydy) / cmd.rho / nonZeroTotalDepth * cmd.wlambda
                                // CouplingTerm from the derivation of the Formulation q -> v
                                + cmd.v / nonZeroTotalDepth * cureq1_mean * wlambda // Improvement in the dam break simulation cmd.wlamda scaled nonZeroTotalDepth against Null, if the node dries out // Peter 06.03.26 Vorzeichen gedreht
                ;
                cureq3_mean += 1. / 3. * (cmd.dvdt + terms_v[j]);
            }

            // residual-basierte Elementausdehnung
            final double cont_res = Math.abs(cureq1_mean);
            final double mom_res  = Math.sqrt(cureq2_mean*cureq2_mean + cureq3_mean*cureq3_mean);

            final double c0 = Math.sqrt(PhysicalParameters.G * ((depth_mean < WATT) ? WATT : depth_mean)); // the shallow water wave velocity
            // Operatornorm for each direction component and then again as euclidean vector norm
            final double operatornorm_x = c0 + Math.abs(u_mean);
            final double operatornorm_y = c0 + Math.abs(v_mean);
            final double operatornorm = Math.sqrt(operatornorm_x * operatornorm_x + operatornorm_y * operatornorm_y);
            final double cont_dimless = cont_res / operatornorm;
            final double mom_dimless  = mom_res * depth_mean / (operatornorm * operatornorm);

            // r_ratio > 1  → Kontinuität dominiert (Wetting/Drying, Fronten) → minHight
            // r_ratio < 1  → Impuls dominiert (reine Advektion)            → getVectorSize
            final double r_ratio = cont_dimless / (mom_dimless + 1e-12);

            // Stetiges, sanftes Morphing (wie dein lmb-Mechanismus)
            final double alpha = Math.min(1.0, 8.0 * r_ratio);   // factor 8.0 is typically in the range of O(10)
            
            // Morphing der Elementausdehnung
            elementsize = (1.0 - alpha) * elementsize + alpha * ele.minHight;

            double tau_cur = 0.5 * elementsize / operatornorm;

            timeStep = tau_cur;
            // Kontinuitaetsgleichung: Galerkin-Anteil (konsistente Massenmatrix, A/6 Diagonale, A/12 Nebendiagonale)
            // und SUPG-Anteil werden gemeinsam in rH gesammelt und gemeinsam mit gl projiziert.
            //     rH_j = -A*terms_eta[j]/3                                   (gelumpter Anteil, Massenaenderung)
            //          - A/12 * sum_{l!=j} (gl_jl*teff[l] - teff[j])         (Austauschanteil Galerkin + SUPG)
            // supg ist hier der SUPG-Knotenwert je Flaeche (ohne ele.area) und auf dem Element summenfrei
            // (sum_j koeffmat[j][k] = 0). Er geht mit terms_eta in die Austauschgroesse ein:
            //     teff[l] = terms_eta[l] + 4*supg[l]   Austausch: fuer gl = 1 ergibt der Austausch exakt
            //                                          Galerkin-Nebendiagonale plus A*supg[j]
            //                                          (sum_{l!=j}(supg[l]-supg[j]) = -3*supg[j])
            // Der Austauschanteil wird mit den Knotenbenetzungen g umverteilt, die Elementsumme bleibt exakt
            // -A/3 * sum(terms_eta), die Masse ist also erhalten.
            final double[] rH = new double[3];
            final double[] teff = new double[3];
            final double[] xchg = new double[3];
            final double[] g = new double[3];
            double gsum = 0., gxchg = 0.;
            for (int j = 0; j < 3; j++) {
                g[j] = (flood > cmds[j].wlambda ? flood : cmds[j].wlambda);
                gsum += g[j];

                final double supg = -tau_cur * (  koeffmat[j][1] * depth_mean * cureq2_mean * g[j]
                                                + koeffmat[j][1] * u_mean * cureq1_mean
                                                + koeffmat[j][2] * depth_mean * cureq3_mean * g[j]
                                                + koeffmat[j][2] * v_mean * cureq1_mean);
                teff[j] = terms_eta[j] + 4. * supg;
            }
            for (int j = 0; j < 3; j++) {
                final CurrentModel2DData cmd = cmds[j];

                double x = 0.;
                for (int l = 0; l < 3; l++) {
                    if (l == j) {
                        continue;
                    }
                    double gl;
                    if (eleCurrentData.iwatt != 0) {
                        // ---- Entkopplung ueber die verbindende Wassersaeule ----
                        // Der Nebendiagonalanteil ist ein Massentransfer entlang der Kante (j,l) mit Quelle s und Ziel t:
                        //   teff[l] < 0: Wasser kommt bei l an und breitet sich zu j aus -> s = l, t = j
                        //   teff[l] > 0: Wasser verlaesst l, j liefert nach              -> s = j, t = l
                        // Geschaltet wird auf teff[l], weil gl genau diese Groesse multipliziert: gl wechselt dort, wo
                        // teff[l] = 0 ist, das Produkt gl*teff[l] bleibt also stetig (wie ein Upwind-Fluss).
                        final boolean rises = teff[l] < 0;
                        final CurrentModel2DData src = rises ? cmds[l] : cmd;
                        final CurrentModel2DData tgt = rises ? cmd : cmds[l];
                        // Verbindende Wassersaeule: Wasserspiegel der Quelle ueber dem hoeheren Boden der Kante
                        // (z ist Bodentiefe, Bodenhoehe = -z): hconn = eta_s + min(z_s, z_t) = min(h_s, eta_s + z_t).
                        // Negativ, wenn der Boden des Ziels ueber dem Quellwasserspiegel liegt (kein Aufstaendern,
                        // Graben wird nicht leergezogen). Bei trockenem Ziel unterhalb ergibt sich min(h_s, deta)/WATT = flood.
                        final double hconn = src.eta + Math.min(src.z, tgt.z);
                        final double phiConn = Math.min(1., Math.max(0., hconn / WATT));
                        // Gefaelle: nur bergauf (Ziel hoeher als Quelle) entkoppelt ein steiler Wasserspiegel, bei gleichem
                        // deta kurze Kanten staerker als lange. Referenzgefaelle DECOUPLING_SLOPE.
                        final double slopeUp = Math.max(0., tgt.eta - src.eta) / ele.distance[l][j];
                        final double phiSlope = Math.max(0., 1. - slopeUp / DECOUPLING_SLOPE);
                        gl = phiConn * phiSlope;
                        if (!rises) {
                            gl *= cmds[l].wlambda;   // Defizit eines fast trockenen Knotens nicht auf den Nachbarn einpraegen
                        }
                    } else {
                        gl = 1.;
                    }
                    x -= ele.area * (gl * teff[l] - teff[j]) / 12.;
                }
                xchg[j] = x;
                gxchg += g[j] * x;
            }
            // Begrenzung des Austauschanteils auf das vorhandene Wasser: ein Knoten kann ueber den Austausch nur so viel
            // abgeben, wie er selbst benetzt ist (cmd.wlambda, nicht flood). Sonst entzieht vor allem der SUPG-Anteil
            // trockenen Knoten an steilen Nass-trocken-Kanten Wasser, das sie nicht haben; setWaterLevel schneidet die
            // negative Tiefe ab und das bei den nassen Nachbarn angekommene Wasser ist dann neu erzeugt.
            // Der gestrichene Entzug wird den empfangenden Knoten anteilig abgezogen, die Elementsumme bleibt null.
            double xpos = 0., xcut = 0.;
            for (int j = 0; j < 3; j++) {
                xchg[j] = (gsum > 0.) ? g[j] * (xchg[j] - gxchg / gsum) : 0.;
                if (xchg[j] < 0.) {
                    final double cut = cmds[j].w1_lambda * xchg[j];
                    xchg[j] -= cut;
                    xcut += cut;
                } else {
                    xpos += xchg[j];
                }
            }
            final double xscale = (xcut < 0. && xpos > 0.) ? Math.max(0., (xpos + xcut) / xpos) : 1.;
            for (int j = 0; j < 3; j++) {
                rH[j] = -ele.area * terms_eta[j] / 3. + ((xchg[j] > 0.) ? xscale * xchg[j] : xchg[j]);
            }

            // Impulsdiffusion (1/h) div(h nu grad(u)) in konservativer Form: Elementmitteltiefe depth_mean im
            // Fluss, Knotentiefe im Nenner, daher kein advektionsartiger Korrekturterm (1/h) grad(h).nu grad(u).
            // h*u-erhaltend in voll nassen Elementen; in teilnassen Elementen (h < WATT) heben sich Knotentiefe
            // und max(h, WATT) nicht auf, der Term wirkt dort wie eine Uferreibung.
            for (int j = 0; j < 3; j++) {

                final CurrentModel2DData cmd = cmds[j];
                final double wlambda = (flood > cmd.wlambda ? flood : cmd.wlambda);
                final double diffusionDepthRatio = depth_mean / Math.max(cmd.totaldepth, CurrentModel2D.WATT);

                // Fehlerkorrektur durchfuehren
                double result_U_i = -tau_cur * (  koeffmat[j][1] * u_mean * cureq2_mean
                                                + koeffmat[j][1] * PhysicalParameters.G * cureq1_mean
                                                + koeffmat[j][2] * v_mean * cureq2_mean) * ele.area;
                        result_U_i -= diffusionDepthRatio * (koeffmat[j][1] * astx * udx + koeffmat[j][2] * asty * udy) * wlambda * ele.area;

                double result_V_i = -tau_cur * (  koeffmat[j][1] * u_mean * cureq3_mean
                                                + koeffmat[j][2] * PhysicalParameters.G * cureq1_mean
                                                + koeffmat[j][2] * v_mean * cureq3_mean) * ele.area;
                        result_V_i -= diffusionDepthRatio * (koeffmat[j][1] * astx * vdx + koeffmat[j][2] * asty * vdy) * wlambda * ele.area;

                final double result_H_i = rH[j];   // Kontinuitaet: SUPG- und Galerkin-Anteil mit gl-Gewichtung, siehe oben

                double puddleLambda = cmd.puddleLambda;

                // Begin standart Galerkin-step (Impulsgleichungen; Kontinuitaet siehe rH oben)
                for (int l = 0; l < 3; l++) {

                    final double vorfak = ele.area * ((l == j) ? 1. / 6. : 1. / 12.);

                    // Impulse Equations
                    result_U_i -= vorfak * terms_u[l];
                    result_V_i -= vorfak * terms_v[l];

                    // puddledetection
                    if (l != j) {
                        puddleLambda = ((puddleLambda < cmds[l].wlambda)
                                ? cmds[l].wlambda
                                : puddleLambda);
                    }

                }

                synchronized (cmd) {
                    cmd.ru += result_U_i;
                    cmd.rv += result_V_i;
                    cmd.reta += result_H_i;

                    cmd.puddleLambda = ((cmd.puddleLambda < puddleLambda) ? puddleLambda : cmd.puddleLambda);

                    cmd._dhdx += detadx * ele.area;
                    cmd._dhdy += detady * ele.area;
                }
            }
        }
        return timeStep;
    } // end ElementApproximation

    /**
     * Setzt die Randbedingungen aller Knoten in vier Phasen. Nur knotenlokale Anteile laufen parallel.
     * Anteile, die Nachbarknoten lesen oder schreiben (Wehr-Glaettung, Extrapolation, Wehr-getV), laufen
     * sequentiell in fester Knotenreihenfolge. Das Ergebnis ist damit unabhaengig von der Thread-Anzahl,
     * und der Austausch -dh/+dh der Wasserstands-Extrapolation bleibt massenerhaltend (keine verlorenen Updates).
     */
    @Override
    public void setBoundaryConditions() {
        applyBoundaryConditions(true);
    }

    /**
     * @param withNeighbourSmoothing false: ohne Phase 2 (nicht idempotent), z.B. fuer die Ergebnisausgabe
     */
    private void applyBoundaryConditions(boolean withNeighbourSmoothing) {
        // Phase 1 (parallel, nur eigener Knoten): Bathymetrie, Wasserstands-RB
        Arrays.stream(fenet.getDOFs()).parallel().forEach(dof -> setLocalBoundaryCondition(dof, time));
        // Phase 2 (sequentiell): Wehr-Glaettung und Extrapolation, schreibt auch Nachbarknoten
        if (withNeighbourSmoothing) {
            for (DOF dof : coupledBoundaryDOFs)
                setCoupledBoundaryCondition(dof);
        }
        // Q-Steuerungen einmal je Zeitpunkt mit den endgueltigen Wasserstaenden
        for (QSteuerung q : qBoundaries)
            q.update(dof_data, time);
        // Phase 3 (parallel, nur eigener Knoten): Geschwindigkeits-RB, Wattstrategie, Reibung, Wind, Dichte
        Arrays.stream(fenet.getDOFs()).parallel().forEach(dof -> setDerivedBoundaryValues(dof, time));
        // Phase 4 (sequentiell): Wehre, getV liest die Nachbarknoten und setzt eta
        for (DOF dof : weirDOFs)
            setWeirVelocity(dof, time);
    }

    /** bestimmt die Knotenlisten fuer die sequentiellen Phasen von setBoundaryConditions, nach dem Einlesen der Wehre */
    private void initBoundaryConditionPhases() {
        final ArrayList<DOF> coupled = new ArrayList<>();
        final ArrayList<DOF> weirs = new ArrayList<>();
        final LinkedHashSet<QSteuerung> qs = new LinkedHashSet<>();
        for (DOF dof : fenet.getDOFs()) { // Reihenfolge = dof.number -> reproduzierbar
            final CurrentModel2DData c = dof_data[dof.number];
            if (c.bWeir != null || c.extrapolate_h || c.extrapolate_u || c.extrapolate_v)
                coupled.add(dof);
            if (c.bWeir != null)
                weirs.add(dof);
            if (c.bQx != null)
                qs.add(c.bQx);
            if (c.bQy != null)
                qs.add(c.bQy);
        }
        coupledBoundaryDOFs = coupled.toArray(new DOF[0]);
        weirDOFs = weirs.toArray(new DOF[0]);
        qBoundaries = qs.toArray(new QSteuerung[0]);
    }

    /**
     * setBoundaryCondition fuer einen einzelnen Knoten, alle Phasen nacheinander.
     * Nur fuer sequentielle Aufrufe, im Zeitschritt wird setBoundaryConditions verwendet.
     * 
     * @param dof
     * @param t
     */
    @Override
    public final void setBoundaryCondition(DOF dof, double t) {
        setLocalBoundaryCondition(dof, t);
        setCoupledBoundaryCondition(dof);
        setDerivedBoundaryValues(dof, t);
        if (dof_data[dof.number].bWeir != null)
            setWeirVelocity(dof, t);
    }

    /** Phase 1: nur der eigene Knoten wird gelesen und geschrieben */
    private void setLocalBoundaryCondition(DOF dof, double t) {
        final CurrentModel2DData currentdata = dof_data[dof.number];

        currentdata.puddleLambda = 0.;

        if (SedimentModel2DData.extract(dof) == null) {
            final BathymetryData2D bathymetrymodeldata = BathymetryData2D.extract(dof);
            if (bathymetrymodeldata != null) {
                currentdata.setBottomLevel(bathymetrymodeldata.z);
            }
            // else {
            // currentdata.z = dof.z; // reicht beim initialiseren
            // }
        }
        // sonst: currentdata.z = sedimentmodeldata.z schon im Sedimentmodell mit setBottomLevel(z) gesetzt

        if (currentdata.bh != null) {
            currentdata.setWaterLevel(currentdata.bh.getValue(t));
            currentdata.detadt = currentdata.bh.getDifferential(t);
        }
    }

    /** Phase 2: liest und schreibt Nachbarknoten, darf nur sequentiell aufgerufen werden */
    private void setCoupledBoundaryCondition(DOF dof) {
        final CurrentModel2DData currentdata = dof_data[dof.number];

        // Glaettung am Wehr, an Knoten mit Wasserstands-RB wirkungslos (bh gilt)
        if (currentdata.bWeir != null && currentdata.bh == null) { // ToDo das verstehe ich nicht! Die Geschwindigkeiten werden am ENDE der
                                         // Methode gesetzt
            final FElement[] felem = dof.getFElements();
            for (FElement elem : felem) {
                for (int ll = 0; ll < 3; ll++) {
                    if (elem.getDOF(ll) == dof) {
                        for (int ii = 1; ii < 3; ii++) {
                            final CurrentModel2DData tmpcdata = dof_data[elem.getDOF((ll + ii) % 3).number];
                            if (tmpcdata.totaldepth > WATT) {
                                currentdata.setWaterLevel(
                                        (999. * currentdata.eta + 1. * tmpcdata.eta) / 1000.);
                            }
                        }
                        break;
                    }
                }
            }
        }

        /* extrapolate no exact defined boundary conditions */
        if ((currentdata.extrapolate_h || currentdata.extrapolate_u || currentdata.extrapolate_v)
                && (currentdata.totaldepth > WATT)) {
            for (FElement elem : dof.getFElements()) {
                for (int ll = 0; ll < 3; ll++) {
                    if (elem.getDOF(ll) == dof) {
                        for (int ii = 1; ii < 3; ii++) {
                            final CurrentModel2DData tmpcdata = dof_data[elem.getDOF((ll + ii) % 3).number];
                            if (tmpcdata.totaldepth > WATT) {
                                if (currentdata.extrapolate_h) {
                                    double dh = (currentdata.eta - tmpcdata.eta) / 10.;
                                    if (tmpcdata.extrapolate_h) {
                                        dh /= 10.;
                                    }
                                    currentdata.setWaterLevel(currentdata.eta - dh);
                                    tmpcdata.setWaterLevel(tmpcdata.eta + dh);
                                }
                                if (currentdata.extrapolate_u) {
                                    final double lambda = Math.min(1., currentdata.totaldepth / 5.);
                                    final double lambdaInv = 1. - lambda;
                                    double du = (currentdata.u - tmpcdata.u * (lambda + lambdaInv * tmpcdata.totaldepth
                                            / Math.max(currentdata.totaldepth, 10 * WATT))) / 10.;
                                    if (tmpcdata.extrapolate_u) {
                                        du /= 10.;
                                    }
                                    currentdata.u -= du;
                                }
                                if (currentdata.extrapolate_v) {
                                    final double lambda = Math.min(1., currentdata.totaldepth / 5.);
                                    final double lambdaInv = 1. - lambda;
                                    double dv = (currentdata.v - tmpcdata.v * (lambda + lambdaInv * tmpcdata.totaldepth
                                            / Math.max(currentdata.totaldepth, 10 * WATT))) / 10.;
                                    if (tmpcdata.extrapolate_v) {
                                        dv /= 10.;
                                    }
                                    currentdata.v -= dv;
                                }
                            } else {
                                if (currentdata.extrapolate_h) {
                                    double dh = (currentdata.eta - tmpcdata.eta) / 10. * tmpcdata.wlambda;
                                    if (tmpcdata.extrapolate_h) {
                                        dh /= 10.;
                                    }
                                    currentdata.setWaterLevel(currentdata.eta - dh);
                                    if (dh < 0.)
                                        tmpcdata.setWaterLevel(tmpcdata.eta + dh);
                                }
                            }
                        }
                        break;
                    }
                }
            }
        }

        /* extrapolate waterlevel on no exact defined boundary conditions */
        if (currentdata.extrapolate_h && currentdata.totaldepth < WATT) {
            final FElement[] felem = dof.getFElements();
            double minh = currentdata.eta;
            for (FElement elem : felem) {
                for (int ll = 0; ll < 3; ll++) {
                    if (elem.getDOF(ll) == dof) {
                        for (int ii = 1; ii < 3; ii++) {
                            final CurrentModel2DData tmpcdata = dof_data[elem.getDOF((ll + ii) % 3).number];
                            minh = Math.min(minh, tmpcdata.w1_lambda * minh + tmpcdata.wlambda * tmpcdata.eta); // Morphen
                        }
                        break;
                    }
                }
            }
            final double dh = (currentdata.eta - minh) / 100. * currentdata.w1_lambda;
            currentdata.setWaterLevel(currentdata.eta - dh);
        }
    }

    /** Phase 3: nur der eigene Knoten wird geschrieben */
    private void setDerivedBoundaryValues(DOF dof, double t) {
        final int i = dof.number;
        final CurrentModel2DData currentdata = dof_data[i];
        final SedimentModel2DData sedimentmodeldata = SedimentModel2DData.extract(dof);
        double d50 = (sedimentmodeldata == null) ? 0.0001 * 1.E-3 : sedimentmodeldata.d50; // [m]

        if (currentdata.bQx != null) {
            currentdata.bQx.update(dof_data, t);
            currentdata.u = currentdata.bQx.getValueAt(i);
            // System.out.println("Knoten "+i+" mit Qx nach U "+currentdata.u);
        }
        if (currentdata.bQy != null) {
            currentdata.bQy.update(dof_data, t);
            currentdata.v = currentdata.bQy.getValueAt(i);
            // System.out.println("Knoten "+i+" mit Qy nach V "+currentdata.v);
        }

        currentdata.totaldepth = currentdata.z + currentdata.eta;

        if (currentdata.bu != null) {
            currentdata.u = currentdata.bu.getValue(t);
            currentdata.dudt = currentdata.bu.getDifferential(t);  // besonders relevant an geschlossenen Raendern mit no-slip RB
        }
        if (currentdata.bv != null) {
            currentdata.v = currentdata.bv.getValue(t);
            currentdata.dvdt = currentdata.bv.getDifferential(t);
        }

        // double depthdt = 0.;
        if (currentdata.bqx != null) {
            if (currentdata.totaldepth > WATT) {
                currentdata.u = currentdata.bqx.getValue(t) / currentdata.totaldepth;
            } else {
                currentdata.u = currentdata.totaldepth / WATT * currentdata.bqx.getValue(t) / WATT;
            }
            // currentdata.dudt = (currentdata.bqx.getDifferential(t) - x[U + i]
            // *(depthdt+currentdata.detadt))/(currentdata.z+x[H + i]);
        }
        if (currentdata.bqy != null) {
            if (currentdata.totaldepth > WATT) {
                currentdata.v = currentdata.bqy.getValue(t) / currentdata.totaldepth;
            } else {
                currentdata.v = currentdata.totaldepth / WATT * currentdata.bqy.getValue(t) / WATT;
            }
            // currentdata.dvdt = (currentdata.bqy.getDifferential(t) - x[V + i]
            // *(depthdt+currentdata.detadt))/(currentdata.z+x[H + i]);
        }

        if(currentdata.outflow) {
                currentdata.restrictVelocityToOutflowOnly();
        }

        /* Wattstrategie fuer Stroemung */
        currentdata.wlambda = Math.min(1., currentdata.totaldepth / WATT);
        currentdata.w1_lambda = 1. - currentdata.wlambda;

        currentdata.cv = Math.sqrt(currentdata.u*currentdata.u + currentdata.v*currentdata.v);

        currentdata.bottomFrictionCoefficient = PhysicalParameters.KINVISCOSITY_WATER; // Bodenreibungskoeffizient

        // Effektive Wassertiefe fuer Reibungsberechnungen
        final double depthForFriction = (currentdata.totaldepth < 0.1) ? 0.1 : currentdata.totaldepth;

//        // bed roughness factor for dunes based on [Karim F. (1995): Bed Configuration and Hydraulic Resistance in Alluvial-Channel Flows, Journal of Hydraulic Engineering, ASCE, Vol.121, No.1, January]
//        double bedRoughnessFactor = 1.;
//        if (sedimentmodeldata != null) {        
//        // ToDo vielleicht vorher noch das skalarprodukt mit dem Geschwindigkeitsvektor bilden?
//            final double lambda = Math.min(1., Math.hypot(sedimentmodeldata.duneLengthX, sedimentmodeldata.duneLengthY)/(4.*dof.meanEdgeLength)); // Verringerung der Rauheit aus Duehnen, wenn das Netz die Duene mit 4 Stuetzstellen selbst Abbilden kann
//            bedRoughnessFactor += (1. - lambda) * 8.92*sedimentmodeldata.duneHeight/((currentdata.totaldepth < 0.1) ? 0.1 : currentdata.totaldepth);
//        }
        double fmudLambda = 0.;
        final FluidMudFlowModel2DData fmuddata = FluidMudFlowModel2DData.extract(dof);
        if (fmuddata != null) {
            currentdata.setBottomLevel(Math.min(-fmuddata.m, currentdata.z));
            fmudLambda = Math.min(1., fmuddata.thickness / (10. * WATT));
            d50 = (1. - fmudLambda) * d50 + fmudLambda * 0.0001E-3; // morphing between d50 and clay [m]
        }
        // ** Nikuradse-Beiwerte
        // Kornrauheit fuer grain Friction (ks= 2 bis 3*d50 in Gaia/Telemac)
        final double ks_grain_effective = 3. * d50;

        // dune rougness van Rijn 1993
        double ks_dune = 0.; // in [m]
        double duneLength = 0.01;
        if (sedimentmodeldata != null) {
            duneLength = Math.sqrt(sedimentmodeldata.duneLengthX * sedimentmodeldata.duneLengthX + sedimentmodeldata.duneLengthY * sedimentmodeldata.duneLengthY);
            final double lambda = Math.min(1., duneLength/(8.*dof.meanEdgeLength)); // Verringerung der Rauheit aus Duehnen, wenn das Netz 8 Stuetzstellen zur Abbildung der Duene nutzt
            // Duenenausrichtung: cos^2(alpha), alpha = Winkel zwischen Duenenlaengenvektor und Stroemungsvektor
            // (volle Formrauheit bei Stroemung in oder entgegen der Richtung des Duenenlaengenvektors, keine bei kammparalleler Stroemung)
            double duneOrientation = 1.;
            if (duneLength > 1.E-6 && currentdata.cv > 1.E-6) {
                final double cosAlpha = (currentdata.u * sedimentmodeldata.duneLengthX + currentdata.v * sedimentmodeldata.duneLengthY)
                        / (currentdata.cv * duneLength);
                duneOrientation = cosAlpha * cosAlpha;
            }
            ks_dune = duneOrientation * (1. - lambda) * 1.1 * 0.7 *sedimentmodeldata.duneHeight * (1.-Math.exp(-25*sedimentmodeldata.duneHeight/Math.max(0.01, duneLength)));
        }

        // Bewuchs
        double ks_benthic = 0.; // in [m]
        final SpartinaAlternifloraModel2DData samd = SpartinaAlternifloraModel2DData.extract(dof);
        if (samd != null) {
            ks_benthic = CurrentModel2DData.Strickler2Nikuradse(samd.getStrickler(currentdata.totaldepth));
        }
        // bottom friction coefficient
        // minimaler Chezybeiwert wird zu 5 gesetzt
        if (nikuradse) {

            // Rauheiten addieren: Netzrauheit (ohne Duenen, mindestens Kornrauheit) + Bewuchs + Duenen
            double ks = Math.max(currentdata.ks, ks_grain_effective) + ks_benthic + ks_dune; // in [m]
            // Schlammauflage
            if (fmuddata != null)
                ks = Math.max(0., ks - fmuddata.thickness);
            // Chezy nach unten begrenzt, sonst Singularitaet bei ks >= 12h (log10 <= 0)
            final double chezy = Math.max(5., 18. * Math.log10(12. * depthForFriction / ks));
            currentdata.bottomFrictionCoefficient += PhysicalParameters.G / Function.sqr(chezy); // Colebrooks / Nikuradse

        } else {

            final double kst = (1.-fmudLambda) * currentdata.kst + fmudLambda * 60; // Erhoehung bei Schlammauflage auf sehr glatt 
            // Rauheiten addieren: die Netzrauheit kst (ohne Duenen, mindestens Kornrauheit) wird in ks umgerechnet,
            // Bewuchs und Duenen kommen hinzu; ohne Zusatzrauheit gilt kst unveraendert
            double ksAdd = ks_benthic + ks_dune; // in [m]
            // Schlammauflage
            if (fmuddata != null)
                ksAdd = Math.max(0., ksAdd - fmuddata.thickness);
            double kstEff = kst;
            if (ksAdd > 0.) {
                final double ks = Math.max(CurrentModel2DData.Strickler2Nikuradse(kst, currentdata.totaldepth), ks_grain_effective) + ksAdd; // in [m]
                kstEff = CurrentModel2DData.Nikuradse2Strickler(ks, currentdata.totaldepth);
            }
            // Strickler
            currentdata.bottomFrictionCoefficient += PhysicalParameters.G / Math.cbrt(depthForFriction) / Function.sqr(kstEff);
        }
        currentdata.bottomFrictionCoefficient *= currentdata.cv; // * rho und Richtungsvektor der Geschwindigkeit spaeter

        /* wind stress coeffizient */
        /* Smith and Banke (1975) */
        if (currentdata.totaldepth > WATT) {
            final MeteorologyData2D meteorologyData2D = MeteorologyData2D.extract(dof);
            if (meteorologyData2D != null) {
                double tau_wind = (0.63 + 0.066 * meteorologyData2D.windspeed) * 1.E-3 * PhysicalParameters.RHO_AIR;
                if (currentdata.bu == null)
                    currentdata.tau_windx = tau_wind * meteorologyData2D.windspeed * meteorologyData2D.windx;
                else
                    currentdata.tau_windx = 0.;
                if (currentdata.bv == null)
                    currentdata.tau_windy = tau_wind * meteorologyData2D.windspeed * meteorologyData2D.windy;
                else
                    currentdata.tau_windy = 0.;
            } else {
                currentdata.tau_windx = 0.;
                currentdata.tau_windy = 0.;
            }
        } else {
            currentdata.tau_windx = 0.;
            currentdata.tau_windy = 0.;
        }

        // aktualisieren der Wasserdichte
        currentdata.rho = PhysicalParameters.RHO_WATER_10;
        // Temperature
        final HeatTransportModel2DData temperature = HeatTransportModel2DData.extract(dof);
        // Saltdata
        final SaltModel2DData saltconcentration = SaltModel2DData.extract(dof);
        if (temperature != null && saltconcentration != null) {
            currentdata.rho = PhysicalParameters.rhoWater(temperature.temperature, saltconcentration.C);
        } else {
            if (temperature != null)
                currentdata.rho = PhysicalParameters.rhoWater(temperature.temperature);
            if (saltconcentration != null)
                currentdata.rho = PhysicalParameters.rhoWater(10, saltconcentration.C);
        }
        // Suspended Load
        if (sedimentmodeldata != null) {
            currentdata.rho += sedimentmodeldata.sC * (PhysicalParameters.RHO_SEDIM - currentdata.rho);
        }
    }

    /** Phase 4: Wehre, getV liest die Nachbarknoten und setzt eta, darf nur sequentiell aufgerufen werden */
    private void setWeirVelocity(DOF dof, double t) {
        final CurrentModel2DData currentdata = dof_data[dof.number];
        // Wehrimplementierung
        if (currentdata.bWeir != null) {
            double[] qu = currentdata.bWeir.getV(dof, currentdata.eta, t);

            if (currentdata.cv > Math.sqrt(qu[0]*qu[0] + qu[1]*qu[1]) && !(currentdata.bWeir instanceof BroadCrestedTopoWeir)) {
                currentdata.u = qu[0];
                currentdata.v = qu[1];
                currentdata.cv = Math.sqrt(qu[0]*qu[0] + qu[1]*qu[1]);
            }
        }
    } // end setBoundaryCondition

    @Override
    public ModelData genData(FElement felement) {
        FTriangle ele = (FTriangle) felement;
        Current2DElementData res = new Current2DElementData();
        CurrentModel2DData cmd0 = CurrentModel2DData.extract(ele.getDOF(0));
        CurrentModel2DData cmd1 = CurrentModel2DData.extract(ele.getDOF(1));
        CurrentModel2DData cmd2 = CurrentModel2DData.extract(ele.getDOF(2));

        res.withWeir = (cmd0.bWeir != null) || (cmd1.bWeir != null) || (cmd2.bWeir != null);

        // Elementmittel des Strickler-Beiwerts (Elder-Anteil der Turbulenz): hier aus der konstanten Vorgabe
        // der Knoten, ein Rauheitsnetz ueberschreibt den Wert beim Einlesen
        res.meanStricklerCoefficient = (cmd0.kst + cmd1.kst + cmd2.kst) / 3.;

        element_data[felement.number] = res;
        return res;
    }

    /**
     * genData generate the nessecery modeldatas for a DOF
     * 
     * @param dof
     * @return
     */
    @Override
    public ModelData genData(DOF dof) {
        // System.out.println("DOF "+dof);
        CurrentModel2DData data = new CurrentModel2DData(dof);
        int dofnumber = dof.number;
        dof_data[dofnumber] = data;

        data.kst = currentdat.constantStrickler;
        data.ks = currentdat.constantNikuradse;

        for (BoundaryCondition bcond : bqx) {
            if (dofnumber == bcond.pointnumber) {
                data.bqx = bcond.function;
                bqx.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bqy) {
            if (dofnumber == bcond.pointnumber) {
                data.bqy = bcond.function;
                bqy.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bu) {
            if (dofnumber == bcond.pointnumber) {
                data.bu = bcond.function;
                bu.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bv) {
            if (dofnumber == bcond.pointnumber) {
                data.bv = bcond.function;
                bv.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bh) {
            if (dofnumber == bcond.pointnumber) {
                data.bh = bcond.function;
                if (bcond.boundary_condition_key == BoundaryCondition.free_surface_outflow) {
                    data.outflow = true;
                    data.initalizeOutflowBoundaryCondition(dof);
                }
                bh.remove(bcond);
                data.boundary = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bQx) {
            if (dofnumber == bcond.pointnumber) {
                data.bQx = (QSteuerung) bcond.function;
                bQx.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : bQy) {
            if (dofnumber == bcond.pointnumber) {
                data.bQy = (QSteuerung) bcond.function;
                bQy.remove(bcond);
                data.boundary = true;
                data.inflowBoundaryCondition = true;
                break;
            }
        }

        for (BoundaryCondition bcond : sQ) {
            if (dofnumber == bcond.pointnumber) {
                data.sourceQ = bcond.function;
                sQ.remove(bcond);
                break;
            }
        }

        for (BoundaryCondition bcond : sh) {
            if (dofnumber == bcond.pointnumber) {
                data.sourceh = bcond.function;
                sh.remove(bcond);
                break;
            }
        }

        return data;
    } // end genData

    /**
     * the method readStricklerCoeff read the datas for strickler coefficients
     * from a JanetBinary-file named filename
     * 
     * @param nam name of the file to be open
     */
    @SuppressWarnings("unused")
    private void readStricklerCoeffFromJanetBin(String filename) {
        int anzAttributes = 0;
        double x, y, kst;
        // NEU WIEBKE 22.02.2007
        boolean hasValidValues = true;
        // ENDE NEU WIEBKE
        int nr;
        short status, kennung;
        int anzPolys, anzEdges, anzPoints = 0, pointsize, trisize, swapMode;
        short sets;
        boolean active, protectBorder, protectConstraints, noPolygon, inPolygon, makeHoles, processFlagsActive;
        boolean noZoom, inZoom, noActive, processActive, processSelected, inPolygonProp, inZoomProp, protectInnerPoints;
        boolean noSelected, closed;
        boolean read_status_byte = false;

        FileIO bin_in = new FileIO();

        try {
            bin_in.fopenbinary(filename, FileIO.input);

            // Netz aus einer Binaerdatei lesen

            // Version auslesen
            float version = bin_in.fbinreadfloat();
            if (version < 1.5f) {
                throw new Exception("Deprecated version of Janet-Binary-Format, version found: " + version
                        + ", current version: 1.8");
            }

            if (version < 1.79) {
                read_status_byte = true;
            }

            System.out.println("\tRead strickler coefficients (in Janet-Binary-Format): " + filename);

            // zunaechst den FileHeader lesen
            boolean writePointNumbers = bin_in.fbinreadboolean();
            boolean writePointAttributes = bin_in.fbinreadboolean();
            anzAttributes = bin_in.fbinreadint();
            boolean writePointStatus = bin_in.fbinreadboolean();
            boolean writeConstraintPolygons = bin_in.fbinreadboolean();
            boolean writeConstraintEdges = bin_in.fbinreadboolean();
            boolean writeElements = bin_in.fbinreadboolean();
            boolean writeElementNumbers = bin_in.fbinreadboolean();
            boolean writeElementKennung = bin_in.fbinreadboolean();
            boolean writeAlphaTestRadius = bin_in.fbinreadboolean();

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitetr mit diskreten Kantentiefen vor??
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers) {
                        nr = bin_in.fbinreadint();
                    } else {
                        nr = i;
                    }

                    // x,y,kst lesen
                    x = bin_in.fbinreaddouble();
                    y = bin_in.fbinreaddouble();
                    kst = bin_in.fbinreaddouble(); // -> kst
                    // Plausibilitaetskontrolle
                    if (!Double.isFinite(kst) || kst <= 0.) {
                        hasValidValues = false;
                    }
                    DOF dof = fenet.getDOF(nr);
                    CurrentModel2DData currentdata = CurrentModel2DData.extract(dof);
                    currentdata.kst = kst;
                    currentdata.ks = CurrentModel2DData.Strickler2Nikuradse(kst);

                    // Status-Flag lesen
                    if (writePointStatus) {
                        bin_in.fbinreadshort();
                    }

                }
                // Abbruch, wenn Netz nicht ok!
                if (!hasValidValues) {
                    System.out.println("***                      FEHLER                       ***");
                    System.out.println("***   Ueberpruefen Sie die Rauheiten des              ***");
                    System.out.println("***   Rauheitennetzes. Das verwendete Netz hat        ***");
                    System.out.println("***   Knoten mit Rauheiten <= 0 oder nicht            ***");
                    System.out.println("***   definierten Rauheiten!                          ***");
                    System.out.println("***   Die Simulation wird abgebrochen                 ***");
                    System.exit(1);
                }
            } else {
                System.out.println("system und strickler.jbf different number of nodes");
                System.exit(1);
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen");
            System.exit(1);
        }

        // Anzahl der Elemente
        FTriangle[] element = (FTriangle[]) fenet.getFElements();
        for (FTriangle element1 : element) {
            DOF[] dofs = element1.getDOFs();
            double smean = 0.;
            for (int j = 0; j < 3; j++) {
                smean += CurrentModel2DData.extract(dofs[j]).kst;
            }
            Current2DElementData.extract(element1).meanStricklerCoefficient = smean / 3.;
        }
    }

    /**
     * the method readStricklerCoeff read the datas for strickler coefficients
     * from a sysdat-file named nam
     * 
     * @param nam name of the file to be open
     */
    @SuppressWarnings("unused")
    private void readStricklerCoeff(String filename) {
        int knoten_nr;
        double x, y, kst;

        String line;

        final FileIO systemfile = new FileIO();
        try {
            systemfile.fopen(filename, FileIO.input, 'C');
        } catch (Exception e) {
            System.out.println("cannot open file: " + filename);
            System.exit(1);
        }

        try {
            System.out.println("\tReading Bottom-Friction-File (in TiCAD-System.Dat-Format): " + filename);

            do {
                line = systemfile.freadLine();
            } while (line.startsWith("C"));
            java.util.StringTokenizer strto = new StringTokenizer(line, " \t\n\r\f,");
            final int rand_knoten = Integer.parseInt(strto.nextToken());

            do {
                line = systemfile.freadLine();
            } while (line.startsWith("C"));

            strto = new StringTokenizer(line, " \t\n\r\f,");
            final int gebiets_knoten = Integer.parseInt(strto.nextToken());

            if (rand_knoten < 0 || rand_knoten > 10000000 || gebiets_knoten < 0 || gebiets_knoten > 10000000) {
                throw new Exception("invalid number of nodes: " + rand_knoten + " + " + gebiets_knoten);
            }

            if ((rand_knoten + gebiets_knoten) != fenet.getNumberofDOFs()) {
                System.out.println("system und strickler.dat different number of nodes");
                System.exit(1);
            }

            // System.out.println(""+rand_knoten+" "+gebiets_knoten);

            // Knoten einlesen
            // DOF[] dof= new DOF[rand_knoten+gebiets_knoten];
            int p_count = 0;
            while (p_count < (rand_knoten + gebiets_knoten)) {
                line = systemfile.freadLine();
                strto = new StringTokenizer(line, " \t\n\r\f,");

                // System.out.println(""+line+"\n");
                if (!line.startsWith("C")) {
                    knoten_nr = Integer.parseInt(strto.nextToken());
                    x = Double.parseDouble(strto.nextToken());
                    y = Double.parseDouble(strto.nextToken());
                    try {
                        kst = Double.parseDouble(strto.nextToken());
                    } catch (NumberFormatException ex) {
                        kst = Double.NaN;
                    }

                    if (!Double.isFinite(kst) || kst <= 0.) { // kst = 0 -> Division durch 0 in der Reibung

                        System.out.println("");

                        System.out.println("********************************       ERROR         ***********************************");
                        System.out.println("Invalid bottom friction value (NaN or <= 0.0) in Bottom Friction-Mesh: <" + filename + "> node number <" + knoten_nr + ">");
                        System.out.println("To correct this problem ensure that node nr <" + knoten_nr + "> has a correct floating point (greater zero)");
                        System.out.println("bottom friction value");
                        System.out.println("*****************************************************************************************");
                        System.out.println("");
                        System.exit(1);
                    }
                    DOF dof = fenet.getDOF(knoten_nr);
                    CurrentModel2DData currentdata =
                            CurrentModel2DData.extract(dof);
                    currentdata.kst = kst;
                    currentdata.ks = CurrentModel2DData.Strickler2Nikuradse(kst);

                    p_count++;
                }

            }
        } catch (Exception e) { // NumberFormatException, fehlende Tokens, Dateiende (line == null)
            System.out.println("error while reading file: " + filename + " (" + e + ")");
            System.exit(1);
        }

        // Anzahl der Elemente
        FTriangle[] element = (FTriangle[]) fenet.getFElements();
        for (FTriangle element1 : element) {
            DOF[] dofs = element1.getDOFs();
            double smean = 0.;
            for (int j = 0; j < 3; j++) {
                smean += CurrentModel2DData.extract(dofs[j]).kst;
            }
            Current2DElementData.extract(element1).meanStricklerCoefficient = smean / 3.;
        }

    }

    /**
     * the method read Nikuradse coefficients datas in [m]
     * from a JanetBinary-file named filename
     * 
     * @param nam name of the file to be open
     */
    @SuppressWarnings("unused")
    private void readNikuradseCoeffFromJanetBin(String filename) {

        nikuradse = true;

        int anzAttributes = 0;
        double x, y, ks;
        // NEU WIEBKE 22.02.2007
        boolean hasValidValues = true;
        // ENDE NEU WIEBKE
        int nr;
        short status, kennung;
        int anzPolys, anzEdges, anzPoints = 0, pointsize, trisize, swapMode;
        short sets;
        boolean active, protectBorder, protectConstraints, noPolygon, inPolygon, makeHoles, processFlagsActive;
        boolean noZoom, inZoom, noActive, processActive, processSelected, inPolygonProp, inZoomProp, protectInnerPoints;
        boolean noSelected, closed;
        boolean read_status_byte = false;

        FileIO bin_in = new FileIO();

        try {
            bin_in.fopenbinary(filename, FileIO.input);

            // Netz aus einer Binaerdatei lesen

            // Version auslesen
            float version = bin_in.fbinreadfloat();
            if (version < 1.5f) {
                throw new Exception("Deprecated version of Janet-Binary-Format, version found: " + version + ", current version: 1.8");
            }

            if (version < 1.79) {
                read_status_byte = true;
            }

            System.out.println("\tRead nikuradse coefficients (in Janet-Binary-Format): " + filename);

            // zunaechst den FileHeader lesen
            boolean writePointNumbers = bin_in.fbinreadboolean();
            boolean writePointAttributes = bin_in.fbinreadboolean();
            anzAttributes = bin_in.fbinreadint();
            boolean writePointStatus = bin_in.fbinreadboolean();
            boolean writeConstraintPolygons = bin_in.fbinreadboolean();
            boolean writeConstraintEdges = bin_in.fbinreadboolean();
            boolean writeElements = bin_in.fbinreadboolean();
            boolean writeElementNumbers = bin_in.fbinreadboolean();
            boolean writeElementKennung = bin_in.fbinreadboolean();
            boolean writeAlphaTestRadius = bin_in.fbinreadboolean();

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitetr mit diskreten Kantentiefen vor??
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers) {
                        nr = bin_in.fbinreadint();
                    } else {
                        nr = i;
                    }

                    // x,y,ks lesen
                    x = bin_in.fbinreaddouble();
                    y = bin_in.fbinreaddouble();
                    ks = bin_in.fbinreaddouble(); // -> ks
                    // Plausibilitaetskontrolle
                    if (!Double.isFinite(ks) || ks <= 0.) {
                        hasValidValues = false;
                    }

                    DOF dof = fenet.getDOF(nr);
                    CurrentModel2DData currentdata = CurrentModel2DData.extract(dof);
                    currentdata.ks = ks; // [m]
                    currentdata.kst = CurrentModel2DData.Nikuradse2Strickler(ks); // nach
                                                                                  // http://www.baw.de/vip/abteilungen/wbk/Publikationen/scn/sc1-99a/node21.htm

                    // Status-Flag lesen
                    if (writePointStatus) {
                        bin_in.fbinreadshort();
                    }

                }
                // Abbruch, wenn Netz nicht ok!
                if (!hasValidValues) {
                    System.out.println("***                      FEHLER                       ***");
                    System.out.println("***   Ueberpruefen Sie die Rauheiten des              ***");
                    System.out.println("***   Rauheitennetzes. Das verwendete Netz hat        ***");
                    System.out.println("***   Knoten mit Rauheiten <= 0 oder nicht            ***");
                    System.out.println("***   definierten Rauheiten!                          ***");
                    System.out.println("***   Die Simulation wird abgebrochen                 ***");
                    System.exit(1);
                }
            } else {
                System.out.println("system und nikuradse.jbf different number of nodes");
                System.exit(1);
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen");
            System.exit(1);
        }

        // Anzahl der Elemente
        FTriangle[] element = (FTriangle[]) fenet.getFElements();
        for (FTriangle element1 : element) {
            DOF[] dofs = element1.getDOFs();
            double smean = 0.;
            for (int j = 0; j < 3; j++) {
                smean += CurrentModel2DData.extract(dofs[j]).kst;
            }
            Current2DElementData.extract(element1).meanStricklerCoefficient = smean / 3.;
        }
    }

    /**
     * the method readNikuradseCoeff read the datas for Nikuradse coefficients in [m]
     * from a sysdat-file named nam
     * 
     * @param nam name of the file to be open
     */
    @SuppressWarnings("unused")
    private void readNikuradseCoeff(String filename) {

        nikuradse = true;

        int knoten_nr;
        double x, y, ks;

        String line;

        final FileIO systemfile = new FileIO();
        try {
            systemfile.fopen(filename, FileIO.input, 'C');
        } catch (Exception e) {
            System.out.println("cannot open file: " + filename);
            System.exit(1);
        }

        try {
            System.out.println("\tReading Nikuradse Coefficients from file (in TiCAD-System.Dat-Format): " + filename);

            do {
                line = systemfile.freadLine();
            } while (line.startsWith("C"));
            java.util.StringTokenizer strto = new StringTokenizer(line, " \t\n\r\f,");
            final int rand_knoten = Integer.parseInt(strto.nextToken());

            do {
                line = systemfile.freadLine();
            } while (line.startsWith("C"));

            strto = new StringTokenizer(line, " \t\n\r\f,");
            final int gebiets_knoten = Integer.parseInt(strto.nextToken());

            if (rand_knoten < 0 || rand_knoten > 10000000 || gebiets_knoten < 0 || gebiets_knoten > 10000000) {
                throw new Exception("invalid number of nodes: " + rand_knoten + " + " + gebiets_knoten);
            }

            if ((rand_knoten + gebiets_knoten) != fenet.getNumberofDOFs()) {
                System.out.println("system and " + filename + " have different number of nodes");
                System.exit(1);
            }

            // Knoten einlesen
            int p_count = 0;
            while (p_count < (rand_knoten + gebiets_knoten)) {
                line = systemfile.freadLine();
                strto = new StringTokenizer(line, " \t\n\r\f,");

                // System.out.println(""+line+"\n");
                if (!line.startsWith("C")) {
                    knoten_nr = Integer.parseInt(strto.nextToken());
                    x = Double.parseDouble(strto.nextToken());
                    y = Double.parseDouble(strto.nextToken());
                    try {
                        ks = Double.parseDouble(strto.nextToken());
                    } catch (NumberFormatException ex) {
                        ks = Double.NaN;
                    }

                    if (!Double.isFinite(ks) || ks <= 0.) { // ks = 0 -> Division durch 0 in der Reibung

                        System.out.println("");

                        System.out.println("********************************       ERROR         ***********************************");
                        System.out.println("Invalid bottom friction value (NaN or <= 0.0) in Bottom Friction-Mesh: <" + filename + "> node number <" + knoten_nr + ">");
                        System.out.println("To correct this problem ensure that node nr <" + knoten_nr + "> has a correct floating point (greater zero)");
                        System.out.println("bottom friction value");
                        System.out.println("*****************************************************************************************");
                        System.out.println("");
                        System.exit(1);
                    }
                    DOF dof = fenet.getDOF(knoten_nr);
                    CurrentModel2DData currentdata =
                            CurrentModel2DData.extract(dof);
                    currentdata.ks = ks; // [m]
                    currentdata.kst = CurrentModel2DData.Nikuradse2Strickler(ks); // nach http://www.baw.de/vip/abteilungen/wbk/Publikationen/scn/sc1-99a/node21.htm

                    p_count++;
                }

            }
        } catch (Exception e) { // NumberFormatException, fehlende Tokens, Dateiende (line == null)
            System.out.println("error while reading file: " + filename + " (" + e + ")");
            System.exit(1);
        }

        // Anzahl der Elemente
        FTriangle[] element = (FTriangle[]) fenet.getFElements();
        for (FTriangle element1 : element) {
            DOF[] dofs = element1.getDOFs();
            double smean = 0.;
            for (int j = 0; j < 3; j++) {
                smean += CurrentModel2DData.extract(dofs[j]).kst;
            }
            Current2DElementData.extract(element1).meanStricklerCoefficient = smean / 3.;
        }

    }

    @Override
    public int getTicadErgMask() {
        return TicadIO.HRES_Z | TicadIO.HRES_V | TicadIO.HRES_H | TicadIO.HRES_SHEAR;
    }

    @Override
    public final void write_erg_xf() {
        try {
            xf_os.writeFloat((float) time);

            // Rand-Werte fuer die Ausgabe setzen, ohne die nicht idempotente Nachbar-Glaettung
            if (MarinaXML.release)
                applyBoundaryConditions(false);

            for (DOF dof : fenet.getDOFs()) {
                CurrentModel2DData current = dof_data[dof.number];
                xf_os.writeFloat((float) current.z);
                if (current.totaldepth < WATT && MarinaXML.release) {
                    xf_os.writeFloat(0.f);
                    xf_os.writeFloat(0.f);
                } else {
                    xf_os.writeFloat((float) current.u);
                    xf_os.writeFloat((float) current.v);
                }
                xf_os.writeFloat((float) current.eta); // skalar1
                if (current.totaldepth < WATT && MarinaXML.release) {
                    xf_os.writeFloat(0.f);
                    xf_os.writeFloat(0.f);
                } else {
                    double taux = current.bottomFrictionCoefficient * current.u * current.rho; // ToDo Schubspannung aus der Orbitalgeschwindigkeit
                    double tauy = current.bottomFrictionCoefficient * current.v * current.rho;
                    xf_os.writeFloat((float) taux);
                    xf_os.writeFloat((float) tauy);
                }
            }
            xf_os.flush();
        } catch (IOException e) {
            System.out.println(this.getClass() + "\n\ttime=" + time + "\n");
            e.printStackTrace();
            System.exit(1);
        }
    }

    private void readWeirXML(String wehrDateiName) {
        try {
            System.out.println("\tRead weirs parameter from " + wehrDateiName);
            JAXBContext jc = JAXBContext.newInstance("de.smile.xml.marina.weirs");
            Unmarshaller u = jc.createUnmarshaller();
            de.smile.xml.marina.weirs.Weirs weirsList = (de.smile.xml.marina.weirs.Weirs) u.unmarshal(new FileInputStream(wehrDateiName));
            List<TWeir> list = weirsList.getWeir();
            for (TWeir w : list) {
                List<Integer> nodes = w.getListofNodes().getNodeID();
                int[] knotennummern = new int[nodes.size()];
                int i = 0;
                for (int j : nodes) {
                    knotennummern[i] = j;
                    i++;
                }
                // BroadCrestedWeir
                if (w.getWeirType().getBroadCrestedWeir() != null) {
                    if (w.getWeirType().getBroadCrestedWeir().getCrestLevel() != null) {
                        if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getConstant() != null) {
                            double crestLevel = w.getWeirType().getBroadCrestedWeir().getCrestLevel().getConstant();
                            new BroadCrestedWeir(crestLevel, knotennummern, fenet);
                        }
                        if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getTimeSeries() != null) {
                            TTimeSeries tsh = w.getWeirType().getBroadCrestedWeir().getCrestLevel().getTimeSeries();
                            List<TItem> timeList = tsh.getItem();
                            int anz = timeList.size();
                            double[][] value = new double[2][anz];
                            i = 0;
                            for (TItem it : timeList) {
                                value[0][i] = it.getTime();
                                value[1][i] = it.getValue();
                                i++;
                            }
                            DiscretScalarFunction1d crestLevelFunnction = new DiscretScalarFunction1d(value);
                            new TimeDependentBroadCrestedWeir(crestLevelFunnction, knotennummern, fenet);
                        }
                        if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled() != null) { // Wasserspiegelkontrolliert
                            ScalarFunction1d waterLevelFunction = null;
                            if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled()
                                    .getWaterLevel().getConstant() != null) {
                                double waterLevel = w.getWeirType().getBroadCrestedWeir().getCrestLevel()
                                        .getWaterLevelControlled().getWaterLevel().getConstant();
                                waterLevelFunction = new ConstantFunction1d(waterLevel);
                            }
                            if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled()
                                    .getWaterLevel().getTimeSeries() != null) {
                                TTimeSeries tsh = w.getWeirType().getBroadCrestedWeir().getCrestLevel()
                                        .getWaterLevelControlled().getWaterLevel().getTimeSeries();
                                List<TItem> timeList = tsh.getItem();
                                int anz = timeList.size();
                                double[][] value = new double[2][anz];
                                i = 0;
                                for (TItem it : timeList) {
                                    value[0][i] = it.getTime();
                                    value[1][i] = it.getValue();
                                    i++;
                                }
                                waterLevelFunction = new DiscretScalarFunction1d(value);
                            }

                            nodes = w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled()
                                    .getListofReferenceNodes().getNodeID();
                            int[] mesureNodeID = new int[nodes.size()];
                            i = 0;
                            for (int j : nodes) {
                                mesureNodeID[i] = j;
                                i++;
                            }
                            WaterLevelControlledBroadCrestedWeir weir = new WaterLevelControlledBroadCrestedWeir(
                                    mesureNodeID, waterLevelFunction, knotennummern, fenet);
                            // Faktoren fuer den Regler lesen
                            if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled()
                                    .getPControllerFactor() != null) {
                                weir.propFactor = w.getWeirType().getBroadCrestedWeir().getCrestLevel()
                                        .getWaterLevelControlled().getPControllerFactor();
                            }
                            if (w.getWeirType().getBroadCrestedWeir().getCrestLevel().getWaterLevelControlled()
                                    .getDControllerFactor() != null) {
                                weir.diffFactor = w.getWeirType().getBroadCrestedWeir().getCrestLevel()
                                        .getWaterLevelControlled().getDControllerFactor();
                            }
                            // initiale Wehrhoehe setzen, wenn vorhanden
                            try {
                                weir.setCrestLevel(w.getWeirType().getBroadCrestedWeir().getCrestLevel()
                                        .getWaterLevelControlled().getInitalCrestLevel());
                            } catch (Exception ex) {
                            }
                        }
                    } else {
                        System.out.println("tag CrestLevel expected");
                    }
                }
                // BroadCrestedTopoWeir
                if (w.getWeirType().getBroadCrestedTopoWeir() != null) {
                    if (w.getWeirType().getBroadCrestedTopoWeir().getCrestLevel() != null) {
                        if (w.getWeirType().getBroadCrestedTopoWeir().getCrestLevel().getConstant() != null) {
                            double crestLevel = w.getWeirType().getBroadCrestedTopoWeir().getCrestLevel().getConstant();
                            new BroadCrestedTopoWeir(crestLevel, knotennummern, fenet);
                        }
                        if (w.getWeirType().getBroadCrestedTopoWeir().getCrestLevel().getTimeSeries() != null) {
                            TTimeSeries tsh = w.getWeirType().getBroadCrestedTopoWeir().getCrestLevel().getTimeSeries();
                            List<TItem> timeList = tsh.getItem();
                            int anz = timeList.size();
                            double[][] value = new double[2][anz];
                            i = 0;
                            for (TItem it : timeList) {
                                value[0][i] = it.getTime();
                                value[1][i] = it.getValue();
                                i++;
                            }
                            DiscretScalarFunction1d crestLevelFunction = new DiscretScalarFunction1d(value);
                            new TimeDependentBroadCrestedTopoWeir(crestLevelFunction, knotennummern, fenet);
                        }
                    } else {
                        System.out.println("tag CrestLevel expected");
                    }
                }

                // UnderFlowTopoWeir
                if (w.getWeirType().getUnderFlowTopoWeir() != null) {
                    if (w.getWeirType().getUnderFlowTopoWeir().getSluiceLevel() != null) {
                        if (w.getWeirType().getUnderFlowTopoWeir().getSluiceLevel().getConstant() != null) {
                            double crestLevel = w.getWeirType().getUnderFlowTopoWeir().getSluiceLevel().getConstant();
                            new UnderFlowTopoWeir(crestLevel, knotennummern, fenet);
                        }
                        if (w.getWeirType().getUnderFlowTopoWeir().getSluiceLevel().getTimeSeries() != null) {
                            TTimeSeries tsh = w.getWeirType().getUnderFlowTopoWeir().getSluiceLevel().getTimeSeries();
                            List<TItem> timeList = tsh.getItem();
                            int anz = timeList.size();
                            double[][] value = new double[2][anz];
                            i = 0;
                            for (TItem it : timeList) {
                                value[0][i] = it.getTime();
                                value[1][i] = it.getValue();
                                i++;
                            }
                            DiscretScalarFunction1d sluiceLevelFunction = new DiscretScalarFunction1d(value);
                            new TimeDependentUnderFlowTopoWeir(sluiceLevelFunction, knotennummern, fenet);
                        }
                    } else {
                        System.out.println("tag SluiceLevel expected");
                    }
                }

                // UnderFlowWeir
                if (w.getWeirType().getUnderFlowWeir() != null) {
                    if (w.getWeirType().getUnderFlowWeir().getSluiceLevel() != null) {
                        if (w.getWeirType().getUnderFlowWeir().getSluiceLevel().getConstant() != null) {
                            double crestLevel = w.getWeirType().getUnderFlowWeir().getSluiceLevel().getConstant();
                            new UnderFlowWeir(crestLevel, knotennummern, fenet);
                        }
                        if (w.getWeirType().getUnderFlowWeir().getSluiceLevel().getTimeSeries() != null) {
                            TTimeSeries tsh = w.getWeirType().getUnderFlowWeir().getSluiceLevel().getTimeSeries();
                            List<TItem> timeList = tsh.getItem();
                            int anz = timeList.size();
                            double[][] value = new double[2][anz];
                            i = 0;
                            for (TItem it : timeList) {
                                value[0][i] = it.getTime();
                                value[1][i] = it.getValue();
                                i++;
                            }
                            DiscretScalarFunction1d sluiceLevelFunction = new DiscretScalarFunction1d(value);
                            new TimeDependentUnderFlowWeir(sluiceLevelFunction, knotennummern, fenet);
                        }
                    } else {
                        System.out.println("tag SluiceLevel expected");
                    }
                }

                // NeedleWeir
                if (w.getWeirType().getNeedleWeir() != null) {
                    if (w.getWeirType().getNeedleWeir().getOpening() != null) {
                        if (w.getWeirType().getNeedleWeir().getOpening().getConstant() != null) {
                            double opening = w.getWeirType().getNeedleWeir().getOpening().getConstant();
                            new NeedleWeir(opening, knotennummern, fenet);
                        }
                        if (w.getWeirType().getNeedleWeir().getOpening().getTimeSeriesOfOpening() != null) {
                            TTimeSeries tsh = w.getWeirType().getNeedleWeir().getOpening().getTimeSeriesOfOpening();
                            List<TItem> timeList = tsh.getItem();
                            int anz = timeList.size();
                            double[][] value = new double[2][anz];
                            i = 0;
                            for (TItem it : timeList) {
                                value[0][i] = it.getTime();
                                value[1][i] = it.getValue();
                                i++;
                            }
                            DiscretScalarFunction1d crestLevelFunnction = new DiscretScalarFunction1d(value);
                            new TimeDependentNeedleWeir(crestLevelFunnction, knotennummern, fenet);
                        }
                        if (w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled() != null) { // Wasserspiegelkontrolliert
                            ScalarFunction1d waterLevelFunction = null;
                            if (w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled().getWaterLevel()
                                    .getConstant() != null) {
                                waterLevelFunction = new ConstantFunction1d(w.getWeirType().getNeedleWeir().getOpening()
                                        .getWaterLevelControlled().getWaterLevel().getConstant());
                            }
                            if (w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled().getWaterLevel()
                                    .getTimeSeries() != null) {
                                TTimeSeries tsh = w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                        .getWaterLevel().getTimeSeries();
                                List<TItem> timeList = tsh.getItem();
                                int anz = timeList.size();
                                double[][] value = new double[2][anz];
                                i = 0;
                                for (TItem it : timeList) {
                                    value[0][i] = it.getTime();
                                    value[1][i] = it.getValue();
                                    i++;
                                }
                                waterLevelFunction = new DiscretScalarFunction1d(value);
                            }
                            nodes = w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                    .getListofReferenceNodes().getNodeID();
                            int[] mesureNodeID = new int[nodes.size()];
                            i = 0;
                            for (int j : nodes) {
                                mesureNodeID[i] = j;
                                i++;
                            }
                            WaterLevelControlledNeedleWeir weir = new WaterLevelControlledNeedleWeir(mesureNodeID,
                                    waterLevelFunction, knotennummern, fenet);
                            // Faktoren fuer den Regler lesen
                            if (w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                    .getPControllerFactor() != null) {
                                weir.propFactor = w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                        .getPControllerFactor();
                            }
                            if (w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                    .getDControllerFactor() != null) {
                                weir.diffFactor = w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                        .getDControllerFactor();
                            }
                            // Initiale Offnungsverhaeltnis setzen [0-geschlossen, 1-Offen]
                            try {
                                weir.setOpening(w.getWeirType().getNeedleWeir().getOpening().getWaterLevelControlled()
                                        .getInitalOpening());
                            } catch (Exception ex) {
                            }
                        }
                    } else {
                        System.out.println("tag Opening expected");
                    }
                }
            }

        } catch (JAXBException | FileNotFoundException e) {
            e.printStackTrace();
        }
    }

    @Override
    public final void timeStep(double dt) {

        resultIsNaN = false;

        setBoundaryConditions();

        maxTimeStep = Double.MAX_VALUE;

        // Elementloop
        performElementLoop();

        // Berechne omega und die Koeffizienten fuer Variable Adams-Bashforth 2. Ordnung
        // einmal vor dem parallelen Stream
        final double beta0, beta1;
        if (previousTimeStep == 0.0) {
            // Erster Schritt: Euler-Integration (beta0=1, beta1=0)
            beta0 = 1.0;
            beta1 = 0.0;
        } else {
            double omega = dt / previousTimeStep / 2.;
            beta0 = 1.0 + omega;
            beta1 = -omega;
        }

        Arrays.stream(fenet.getDOFs()).parallel().forEach(dof -> {

            final CurrentModel2DData cmd = dof_data[dof.number];
            final SedimentModel2DData smd = SedimentModel2DData.extract(dof);

            final double area = dof.lumpedMass * 3.;

            cmd.dhdx = cmd._dhdx / area;   cmd._dhdx=0.;
            cmd.dhdy = cmd._dhdy / area;   cmd._dhdy=0.;

            cmd.ru /= dof.lumpedMass;
            cmd.rv /= dof.lumpedMass;
            cmd.reta /= dof.lumpedMass;

            final double ru = beta0 * cmd.ru + beta1 * cmd.dudt;  // zusaetzlichen Stabilisierung in Anlehnung am expliziten Adams-Bashford 2. Ordnung mit variabler Schrittweite
            final double rv = beta0 * cmd.rv + beta1 * cmd.dvdt;  // zusaetzlichen Stabilisierung in Anlehnung am expliziten Adams-Bashford 2. Ordnung mit variabler Schrittweite
            double reta = beta0 * cmd.reta + beta1 * cmd.detadt;  // zusaetzlichen Stabilisierung in Anlehnung am expliziten Adams-Bashford 2. Ordnung mit variabler Schrittweite

            cmd.dudt = cmd.ru;  cmd.ru=0.;
            cmd.dvdt = cmd.rv;  cmd.rv=0.;
            cmd.detadt = cmd.reta;  cmd.reta=0.;

            // Quellen und Senken fuer das Oberflaechenwasser bestimmen
            double source_dhdt = 0;
            if (cmd.sourceh != null) {
                source_dhdt = cmd.sourceh.getValue(time);
            }
            if (cmd.sourceQ != null) {
                // Kontrollvolumen der gelumpten Massenmatrix ist lumpedMass
                source_dhdt += cmd.sourceQ.getValue(time) / dof.lumpedMass;
            }
            final GroundWater2DData gwdata = GroundWater2DData.extract(dof);
            if (gwdata != null) {
                // Massenerhalt: gleicher Austauschterm wie im Grundwassermodell, aber mit umgekehrtem Vorzeichen
                source_dhdt -= gwdata.source;
            } else {
                source_dhdt -= infiltrationRate;
                source_dhdt -= 5.E-8 * (1. - cmd.puddleLambda); // Verdunsten in Pfuetzen (5e-8 m/s = 4.3 mm/d), nur ohne Grundwasserkopplung
            }
            reta += source_dhdt;

            cmd.u += dt * ru;
            cmd.v += dt * rv;
            cmd.u *= cmd.puddleLambda; cmd.v *= cmd.puddleLambda; // in Pfuetzen keine Stroemung

            cmd.setWaterLevel(cmd.eta + dt * reta);
            // ToDo Sedimentmodel?!
            if (smd != null) {
                // tau_b*_extra (Sekundaerstroemung) wird ausschliesslich im SedimentModel2D berechnet und gehalten
                cmd.tauBx = cmd.rho * (smd.bedDragCoeff * cmd.u + smd.tau_bx_extra);
                cmd.tauBy = cmd.rho * (smd.bedDragCoeff * cmd.v + smd.tau_by_extra);
            } else {
                cmd.tauBx = 0.;
                cmd.tauBy = 0.;
            }

            boolean rIsNaN = Double.isNaN(ru) || Double.isNaN(rv) || Double.isNaN(reta);
            if (rIsNaN) {
                    System.out.println("CurrentModel2D is NaN bei " + dof.number + " dh/dt=" + reta + " du/dt="+ru+" dv/dt="+rv);
            }
            resultIsNaN |= rIsNaN;
        });

        // Aktualisiere den vorherigen Zeitschritt für das gesamte Modell
        this.previousTimeStep = dt;
        this.time += dt*speedUpFactor;

        if (resultIsNaN) {
            System.out.println("Time=" + this.time + " and timestep is " + dt);
            write_erg_xf();
            try {
                xf_os.close();
            } catch (IOException e) {}
            System.exit(1);
        }
    }
}
