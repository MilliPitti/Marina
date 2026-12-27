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

import de.smile.marina.MarinaXML;
import de.smile.marina.PhysicalParameters;
import de.smile.marina.TimeDependentModel;
import de.smile.marina.fem.*;
import de.smile.marina.fem.model.ground.SoilModel3DData;
import de.smile.marina.fem.model.hydrodynamic.BoundaryCondition;
import de.smile.marina.fem.model.hydrodynamic.dim3.CurrentModel3D;
import de.smile.marina.fem.model.hydrodynamic.dim3.CurrentModel3DData;
import de.smile.marina.io.FileIO;
import de.smile.marina.io.SmileIO;
import de.smile.marina.io.TicadIO;
import de.smile.xml.marina.TSSSFileType;
import java.io.*;
import static java.lang.Math.max;
import static java.lang.Math.min;
import java.nio.charset.Charset;
import java.nio.file.*;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * this class describe a depth integrated morphodynamic model including bottom
 * load, suspened transport and bottom evolution
 * 
 * @author Peter Milbradt
 * @version 4.12.7
 */
public class SedimentModel2D extends TimeDependentFEApproximation implements FEModel, TicadModel, TimeDependentModel {

    public static enum InitialValues {
        D50, DMIN, DMAX, SORTING, MAINTAINEDDEPTH, MAXEROSION, NOERODIBLEHORIZON
    };

    private boolean basedOnCurrentModel3D = false;

    private SedimentModel2DData[] dof_data = null;
    private SedimentElementData[] element_data = null;

    private CurrentModel2DData[] dof_currentdata = null;
    private Current2DElementData[] element_currentdata = null;

    private DataOutputStream xf_os = null;

    private final ArrayList<BoundaryCondition> bsc = new ArrayList<>();
    private final ArrayList<BoundaryCondition> bz = new ArrayList<>();
    private final ArrayList<BoundaryCondition> bd50 = new ArrayList<>();

    private BedLoad2DFormulation bl = null;
    private SuspendedLoad2DFormulation sl = null;

    private final SedimentDat sedimentdat;

    protected static double morphFactor = 1.; // morphological Factor
    @SuppressWarnings("unused")
    private double morphologicalTime; // ist startTime + dt*morphFactor

    // true, wenn sC als Gleichgewichtskonzentration initialisiert wurde (siehe updateInitialBedShearStress)
    private boolean initialConcentrationIsEquilibrium = false;

    private double previousTimeStep = 0.0; // Speichert den vorherigen Zeitschritt fuer das gesamte Modell
    private double currentTimeStep = 0.0; // aktueller Zeitschritt (0 vor dem ersten Zeitschritt), fuer die Begrenzung
                                          // des Geschiebetransports ueber duennem Film in setBoundaryCondition
    // Sicherheitsfaktor der Begrenzung des Geschiebetransports ueber duennem Film: der Film ueber dem
    // nichterodierbaren Horizont reicht fuer mindestens FILM_SAFETY morphologische Zeitschritte
    private static final double FILM_SAFETY = 4.;
    // Ablenkung der Sohlschubspannung durch die Spiralstroemung: tan(delta) = BETA / ALPHA_SEC * I / |u|
    private static final double ALPHA_SEC = .75; // 0.75 raue Sohle, 1. glatte Sohle
    private static final double ALPHA_STAR = 1.; // 1 nach MIKE 21C mit gravitativem Transport, 0.5 ohne
    // Speicherterm d(h*sC)/dt in der Exnergleichung: Die Sohle aendert sich mit div(qTotal) + d(h*sC)/dt, also mit dem
    // Nettoaustausch zwischen Sohle und Wassersaeule, nicht nur mit der Divergenz des Transports. Die Aenderung des
    // Vorrats wird bei festgehaltener Sohle bestimmt (nur aus der Aenderung von sC und des Wasserspiegels), damit die
    // mit morphFactor beschleunigte Sohlaenderung nicht ueber die Wassertiefe auf sich selbst zurueckwirkt.

    public static double WATT = 0.05; // Wattgrenze des SedimentModell, eigentlich abhaengig von den
                                      // Gueltigkeitsgrenzen der Transportformel

    boolean withSoilModel3DData = false;
    int modulo = 1;
    int wrtInt = 0;

    public SedimentModel2D(CurrentModel2D currentmodel, SedimentDat sedimentdat) {
        System.out.println("SedimentModel2D initialization");
        this.referenceDate = sedimentdat.referenceDate;
        this.epsgCode = sedimentdat.epsgCode;
        fenet = currentmodel.fenet;
        dof_currentdata = currentmodel.dof_data;
        element_currentdata = currentmodel.element_data;

        femodel = this;
        this.sedimentdat = sedimentdat;

        initialSedimentModel2D(sedimentdat);
    }

    public SedimentModel2D(CurrentModel3D currentmodel, SedimentDat sedimentdat) {

        this.basedOnCurrentModel3D = true;

        System.out.println("SedimentModel2D initalization");
        this.referenceDate = sedimentdat.referenceDate;
        this.epsgCode = sedimentdat.epsgCode;
        fenet = currentmodel.fenet;

        // initialization of Current2DDate based on the values of the Current3DModel
        dof_currentdata = new CurrentModel2DData[fenet.getNumberofDOFs()];
        DOF[] doffs = fenet.getDOFs();
        for (DOF doff : doffs) {
            CurrentModel3DData c3dData = CurrentModel3DData.extract(doff);
            int dofnumber = doff.number;
            dof_currentdata[dofnumber] = c3dData.getCurrentModel2DData(null);
            doff.addModelData(dof_currentdata[dofnumber]);
        }
        element_currentdata = new Current2DElementData[fenet.getNumberofFElements()];
        for (FElement felement : fenet.getFElements()) {
            FTriangle ele = (FTriangle) felement;
            element_currentdata[ele.number] = CurrentModel3DData.getCurrent2DElementData(ele, null);
        }
        // end of initialization

        femodel = this;
        this.sedimentdat = sedimentdat;

        initialSedimentModel2D(sedimentdat);
    }

    private void initialSedimentModel2D(SedimentDat sedimentdat) {

        morphFactor = this.sedimentdat.morphFactor;
        // ** SoilModel
        withSoilModel3DData = this.sedimentdat.withSoilModel3DData;
        modulo = this.sedimentdat.modulo;
        if (withSoilModel3DData) {
            System.out.println("\t ** with SoilModel3D ** ");
            System.out.println("\t \t A SoilModel result file is written at every " + modulo + "th time step.");
        }

        dof_data = new SedimentModel2DData[fenet.getNumberofDOFs()];
        element_data = new SedimentElementData[fenet.getNumberofFElements()];

        bl = sedimentdat.bl;
        sl = sedimentdat.sl;

        setNumberOfThreads(this.sedimentdat.NumberOfThreads);

        if (this.sedimentdat.rndwerte_name != null)
            readBoundCond();

        // DOFs initialisieren
        initialDOFs();

        // read maxerosion
        boolean maxerosionSet = false;
        if (sedimentdat.noErodibleHorizonFileName != null && !maxerosionSet) {
            if (sedimentdat.noErodibleHorizonFileType == SmileIO.MeshFileType.SystemDat) {
                readInitalValueFromXF4(sedimentdat.noErodibleHorizonFileName, InitialValues.NOERODIBLEHORIZON);
                maxerosionSet = true;
            }
            if (sedimentdat.noErodibleHorizonFileType == SmileIO.MeshFileType.JanetBin) {
                readInitalValueFromJanetBin(sedimentdat.noErodibleHorizonFileName, InitialValues.NOERODIBLEHORIZON);
                maxerosionSet = true;
            }
        }
        if (!Double.isNaN(sedimentdat.noErodibleHorizon) && !maxerosionSet) {
            for (DOF dof : fenet.getDOFs()) {
                SedimentModel2DData.extract(dof).zh = Math.max(dof.z, sedimentdat.noErodibleHorizon);
            }
            maxerosionSet = true;
        }

        /*
         * Wenn sowohl noErodibleHorizon als auch MaxErosionsTiefe gesetzt wurde nehme
         * das Minimum
         */
        if (sedimentdat.maxErosionFileName != null && maxerosionSet) {
            // if(sedimentdat.maxerosionFileType==SmileIO.MeshFileType.SystemDat){
            // readMaxErosion(sedimentdat.maxErosionFileName);}
            if (sedimentdat.maxerosionFileType == SmileIO.MeshFileType.JanetBin) {
                double[] dz = readMaxErosionFromJanetBinAsdoubleArray(sedimentdat.maxErosionFileName);
                for (int i = 0; i < dz.length; i++) {
                    DOF dof = fenet.getDOF(i);
                    dof_data[i].zh = Math.min(dof_data[i].zh, dof.z + dz[i]);
                }

            }
        }

        if (sedimentdat.maxErosionFileName != null && !maxerosionSet) {
            if (sedimentdat.maxerosionFileType == SmileIO.MeshFileType.SystemDat) {
                readInitalValueFromXF4(sedimentdat.maxErosionFileName, InitialValues.MAXEROSION);
                maxerosionSet = true;
            }
            if (sedimentdat.maxerosionFileType == SmileIO.MeshFileType.JanetBin) {
                readInitalValueFromJanetBin(sedimentdat.maxErosionFileName, InitialValues.MAXEROSION);
                maxerosionSet = true;
            }
        }
        if (!maxerosionSet) {
            System.out.println("\tGlobal maximum erodible depths of " + sedimentdat.MaxErosionsTiefe + " m");
            for (DOF dof : fenet.getDOFs()) {
                SedimentModel2DData.extract(dof).zh = dof.z + sedimentdat.MaxErosionsTiefe;
            }
        }

        /* Erosionstiefen an Wehren auf 0 Setzen */
        FElement[] felement = fenet.getFElements();
        for (int j = 0; j < felement.length; j++) {
            if (element_currentdata[j].withWeir) {
                DOF[] dofs = felement[j].getDOFs();
                for (int k = 0; k < 3; k++) {
                    dof_data[dofs[k].number].zh = dofs[k].z;
                }
            }
        }

        // read MaintainedDepth
        if (sedimentdat.maintainedDepthFileName != null) {
            if (sedimentdat.maintainedDepthFileType == SmileIO.MeshFileType.SystemDat)
                readInitalValueFromXF4(sedimentdat.maintainedDepthFileName, InitialValues.MAINTAINEDDEPTH);
            if (sedimentdat.maintainedDepthFileType == SmileIO.MeshFileType.JanetBin)
                readInitalValueFromJanetBin(sedimentdat.maintainedDepthFileName, InitialValues.MAINTAINEDDEPTH);
        } else {
            for (DOF dof : fenet.getDOFs()) {
                SedimentModel2DData.extract(dof).maintainedDepth = sedimentdat.maintainedDepth;
            }
        }

        if (sedimentdat.singleSSPFileName != null) {
            if (sedimentdat.singleSSPFileType == TSSSFileType.CSV) {
                readInitalSedimentParameterFromCSV(sedimentdat.singleSSPFileName);
            }
        }
        // read d50
        if (sedimentdat.d50FileName != null) {
            if (sedimentdat.d50FileType == SmileIO.MeshFileType.SystemDat)
                readInitalValueFromXF4(sedimentdat.d50FileName, InitialValues.D50);
            if (sedimentdat.d50FileType == SmileIO.MeshFileType.JanetBin)
                readInitalValueFromJanetBin(sedimentdat.d50FileName, InitialValues.D50);
        } else if (sedimentdat.singleSSPFileName == null) {
            System.out.println("\tGlobal d50 = " + sedimentdat.standardD50 + " m");
            for (DOF dof : fenet.getDOFs()) {
                SedimentModel2DData.extract(dof).initialD50(sedimentdat.standardD50);
            }
        }

        // read dmin
        if (sedimentdat.dminFileName != null) {
            if (sedimentdat.dminFileType == SmileIO.MeshFileType.SystemDat)
                readInitalValueFromXF4(sedimentdat.dminFileName, InitialValues.DMIN);
            if (sedimentdat.dminFileType == SmileIO.MeshFileType.JanetBin)
                readInitalValueFromJanetBin(sedimentdat.dminFileName, InitialValues.DMIN);
        } else if (sedimentdat.singleSSPFileName == null) {
            final boolean dminIsNaN = Double.isNaN(sedimentdat.lowerGrainSize);
            if (!dminIsNaN)
                System.out.println("\tGlobal dmin = " + sedimentdat.lowerGrainSize + " m");
            else
                System.out.println("\tGlobal dmin = d50/10");
            for (DOF dof : fenet.getDOFs()) {
                if (!dminIsNaN)
                    SedimentModel2DData.extract(dof).dmin = sedimentdat.lowerGrainSize;
                else {
                    SedimentModel2DData smd = SedimentModel2DData.extract(dof);
                    smd.dmin = smd.d50 / 10.;
                }
            }
        }

        // read dmax
        if (sedimentdat.dmaxFileName != null) {
            if (sedimentdat.dmaxFileType == SmileIO.MeshFileType.SystemDat)
                readInitalValueFromXF4(sedimentdat.dmaxFileName, InitialValues.DMAX);
            if (sedimentdat.dmaxFileType == SmileIO.MeshFileType.JanetBin)
                readInitalValueFromJanetBin(sedimentdat.dmaxFileName, InitialValues.DMAX);
        } else if (sedimentdat.singleSSPFileName == null) {
            final boolean dmaxIsNaN = Double.isNaN(sedimentdat.upperGrainSize);
            if (!dmaxIsNaN)
                System.out.println("\tGlobal dmax = " + sedimentdat.upperGrainSize + " m");
            else
                System.out.println("\tGlobal dmax = d50*10");
            for (DOF dof : fenet.getDOFs()) {
                if (!dmaxIsNaN)
                    SedimentModel2DData.extract(dof).dmax = sedimentdat.upperGrainSize;
                else {
                    SedimentModel2DData smd = SedimentModel2DData.extract(dof);
                    smd.dmax = smd.d50 * 10;
                }
            }
        }

        // read initalSorting
        if (sedimentdat.initalSortingFileName != null) {
            if (sedimentdat.initalSortingFileType == SmileIO.MeshFileType.SystemDat)
                readInitalValueFromXF4(sedimentdat.initalSortingFileName, InitialValues.SORTING);
            if (sedimentdat.initalSortingFileType == SmileIO.MeshFileType.JanetBin)
                readInitalValueFromJanetBin(sedimentdat.initalSortingFileName, InitialValues.SORTING);
        } else if (sedimentdat.singleSSPFileName == null) {
            final boolean initalSortingIsNaN = Double.isNaN(sedimentdat.initalSorting);
            if (!initalSortingIsNaN)
                System.out.println("\tGlobal initalSorting = " + sedimentdat.initalSorting + " [mm]");
            else
                System.out.println("\tGlobal initalSorting = 1 [mm]");
            for (DOF dof : fenet.getDOFs()) {
                if (!initalSortingIsNaN)
                    SedimentModel2DData.extract(dof).initialSorting = sedimentdat.initalSorting;
                else {
                    SedimentModel2DData.extract(dof).initialSorting = 1.;
                }
            }
        }

        for (DOF dof : fenet.getDOFs()) {
            SedimentModel2DData sdata = SedimentModel2DData.extract(dof);
            sdata.cfs = sedimentdat.csf; // set critical Shields Function
            sdata.initalUpdate();
        }

        // element results initialization
        initialElementModelData();

        // initialisieren der punktbezogenen Gradienten
        initialBottomGradientsAtPoints();

        setMaxTimeStep(estimateCourantTimeStepFromState());

        try {
            xf_os = new DataOutputStream(new FileOutputStream(sedimentdat.xferg_name));
            // Setzen der Ergebnismaske
            TicadIO.write_xf(xf_os, this);
        } catch (FileNotFoundException e) {
            System.out.println("The file " + sedimentdat.xferg_name + " cannot be opened");
            System.out.println(e.getMessage());
            throw new RuntimeException(e);
        }
    }

    private void initialBottomGradientsAtPoints() {

        // Berechnen der Elementgradienten
        for (FElement felement : fenet.getFElements()) {
            FTriangle element = (FTriangle) felement;
            final double[][] koeffmat = element.getkoeffmat();
            SedimentElementData eleSedimentData = element_data[element.number];
            double dzdx = 0.; // Tiefe
            double dzdy = 0.; // Tiefe
            for (int j = 0; j < 3; j++) {
                DOF dof = element.getDOF(j);
                SedimentModel2DData sedimentmodeldata = dof_data[dof.number];
                dzdx += sedimentmodeldata.z * koeffmat[j][1];
                dzdy += sedimentmodeldata.z * koeffmat[j][2];
            }
            eleSedimentData.dzdx = dzdx;
            eleSedimentData.dzdy = dzdy;
            // caculate Bottomslope
            final double bottomslope = Math.sqrt(dzdx * dzdx + dzdy * dzdy + 1.);
            eleSedimentData.bottomslope = bottomslope;
        }

        // initialisieren der punktbezogenen Gradienten
        for (DOF dof : fenet.getDOFs()) {
            SedimentModel2DData data = dof_data[dof.number];
            data._bottomslope = 0.;
            for (FElement felem : dof.getFElements()) {
                FTriangle element = (FTriangle) felem;
                SedimentElementData eleSedimentData = element_data[element.number];
                data._bottomslope += eleSedimentData.bottomslope * element.area;
            }
            data.bottomslope = data._bottomslope / (dof.lumpedMass * 3.);
        }
    }

    public SuspendedLoad2DFormulation getSuspendedLoad2DFormulation() {
        return sl;
    }

    public void setSuspendedLoad2DFormulation(SuspendedLoad2DFormulation s) {
        this.sl = s;
    }

    @Override
    public int getTicadErgMask() {
        // Setzen der Ergebnismaske (Tiefe, TotalSedimentTransport (qx,qy) ,
        // Konzentration des suspendierten Sedimentes, Korndurchmesser d_50,
        // DuenenHoehe, DuenenLaengenVektor, Porosity)
        return TicadIO.HRES_Z | TicadIO.HRES_V | TicadIO.HRES_H | TicadIO.HRES_SALT | TicadIO.HRES_EDDY
                | TicadIO.HRES_SHEAR | TicadIO.HRES_AH;
    }

    /**
     * Berechnet den Kornreibungsbeiwert (Soulsby 1997). Ohne Duenenformrauheit: der Formwiderstand der Duenen
     * bewegt kein Korn; er wirkt ueber die Gesamtreibung des Stroemungsmodells (ks_dune in CurrentModel2D) und
     * ueber die daraus abgeleitete Schubgeschwindigkeit uStar (totalShearVelocity).
     */
    private void updateBedDragCoeff(SedimentModel2DData smd, CurrentModel2DData cmd) {
        smd.bedDragCoeff = 1. / 49.
                * Math.pow(smd.d50 / Math.max(CurrentModel2D.WATT, cmd.totaldepth), 2. / 7.)
                * Math.max(0.001, smd.cv);
    }

    // ------------------------------------------------------------------------
    // initalSolution
    // ------------------------------------------------------------------------
    public void initialSolution(double time) {
        System.out.println("\tinitialization of values");
        DOF[] dof = fenet.getDOFs();
        for (int j = 0; j < dof.length; j++)
            dof_data[j].z = dof[j].z;
        synchronizeInitialState(time, true, false);
    }

    /**
     * Gemeinsame Initialisierung aller Startpfade: Sohlhoehe im Stroemungsmodell,
     * kornabhaengige Groessen (setD50), Bodenmodell, punktbezogene Gradienten,
     * Kornreibungsbeiwert smd.bedDragCoeff sowie die daraus abgeleitete
     * Bodenschubspannung (tauB, uStar) - konsistent zu dem, was CurrentModel2D im
     * ersten Zeitschritt verwendet. Optional wird sC als Gleichgewichtskonzentration
     * sl.getConcentration(...) initialisiert.
     * Voraussetzung: smd.z (und ggf. d50, porosity, sC) sind vom aufrufenden
     * Startpfad bereits gesetzt.
     *
     * @param time                     Startzeit
     * @param equilibriumConcentration true: sC = sl.getConcentration(dof), sonst
     *                                 bleibt das vorgegebene sC erhalten
     * @param keepPorosity             true: eingelesene Porositaet nicht durch
     *                                 setD50 ueberschreiben
     */
    private void synchronizeInitialState(double time, boolean equilibriumConcentration, boolean keepPorosity) {
        DOF[] dof = fenet.getDOFs();
        for (int j = 0; j < dof.length; j++) {
            SedimentModel2DData smd = dof_data[j];
            CurrentModel2DData cmd = dof_currentdata[j];

            if (!basedOnCurrentModel3D) {
                cmd.setBottomLevel(smd.z);
            }
            final double porosity = smd.porosity;
            smd.setD50(smd.d50);
            if (keepPorosity)
                smd.porosity = porosity;

            if (withSoilModel3DData)
                ((SoilModel3DData) smd).update(time);
        }

        // punktbezogene Gradienten vor der Konzentrationsberechnung bestimmen
        initialBottomGradientsAtPoints();

        initialConcentrationIsEquilibrium = equilibriumConcentration;
        updateInitialBedShearStress();

        setMaxTimeStep(estimateCourantTimeStepFromState());
    }

    /**
     * Schubgeschwindigkeit aus der Gesamtschubspannung des Stroemungsmodells (Korn-, Form- und Bewuchsrauheit):
     * u* = sqrt(bottomFrictionCoefficient * cv), mindestens die Korn-Schubgeschwindigkeit sqrt(tauB / rho).
     * Sie bestimmt die Turbulenz, die das Korn in Schwebe haelt (Ablosewirbel hinter den Duenen) und wird fuer
     * alle Suspensionsgroessen verwendet: f_w und Energieterm (Bagnold1966),
     * Rouse-Zahl P. Bewegungsbeginn, Geschiebe und Transportrichtung bleiben bei der Kornschubspannung tauB.
     * Ohne Gesamtreibung (z.B. basedOnCurrentModel3D) gilt die Korn-Schubgeschwindigkeit.
     */
    private static double totalShearVelocity(CurrentModel2DData cmd, double tauB) {
        if (tauB <= 1e-10)
            return 0.0;
        return Math.sqrt(Math.max(cmd.bottomFrictionCoefficient * cmd.cv, tauB / cmd.rho));
    }

    /**
     * Setzt bedDragCoeff und die daraus abgeleitete Bodenschubspannung (tauB, uStar)
     * konsistent zum aktuellen Anfangszustand (inkl. Duenenformrauheit). Wurde sC als
     * Gleichgewichtskonzentration initialisiert, wird sie mit der neuen Schubspannung
     * neu bestimmt. Wird nach dem Einlesen der Duenenparameter erneut aufgerufen.
     */
    private void updateInitialBedShearStress() {
        DOF[] dof = fenet.getDOFs();
        // bedDragCoeff und konsistente Bodenschubspannung vor sl.getConcentration setzen,
        // damit bei Start aus restart.bin nicht die Gesamt-Manning-Schubspannung verwendet wird
        for (int j = 0; j < dof.length; j++) {
            SedimentModel2DData smd = dof_data[j];
            CurrentModel2DData cmd = dof_currentdata[j];

            smd.duneLength = Math.hypot(smd.duneLengthX, smd.duneLengthY);

            smd.u = cmd.u;
            smd.v = cmd.v;
            smd.cv = cmd.cv;
            updateBedDragCoeff(smd, cmd);

            if (!basedOnCurrentModel3D) {
                cmd.tauBx = cmd.rho * smd.bedDragCoeff * cmd.u;
                cmd.tauBy = cmd.rho * smd.bedDragCoeff * cmd.v;
            }
            final double tauB = Math.hypot(cmd.tauBx, cmd.tauBy);
            smd.tauB = tauB;
            smd.uStar = totalShearVelocity(cmd, tauB);

            if (initialConcentrationIsEquilibrium)
                smd.sC = sl.getConcentration(dof[j]);
        }
    }

    public void readInitialSoilModel3DDataFromCVS(String csvFileame) {
        readInitialSoilModel3DDataFromCVS(csvFileame, true);
    }

    public void readInitialSoilModel3DDataFromCVS(String csvFileame, boolean coarsen) {
        System.out.println("\tRead inital SoilModel3DData from " + csvFileame);
        try (BufferedReader reader = Files.newBufferedReader(FileSystems.getDefault().getPath(csvFileame))) {
            reader.readLine(); // Kopfzeile lesen
            String line;
            int biggestDofNumber = 0;
            while ((line = reader.readLine()) != null) {
                try {
                    String[] split = line.split(";");
                    int dofNumber = Integer.parseInt(split[0].trim());
                    biggestDofNumber = Math.max(biggestDofNumber, dofNumber);
                    SoilModel3DData sm3d = (SoilModel3DData) dof_data[dofNumber];
                    SoilModel3DData.LayerValues layer = new SoilModel3DData.LayerValues(line);
                    if (Double.isNaN(layer.sorting))
                        layer.sorting = 1.;
                    if (!Double.isNaN(layer.zl))
                        sm3d.layerValues.push(layer);
                } catch (Exception e) {
                    System.out.println(e.getMessage());
                } // wenn z.B. keine Daten an einem Knoten vorliegen
            }
            if (biggestDofNumber == 0) {
                System.out.println("!Initialisierung mit nur einer Schichtvorgabe!");
                SoilModel3DData sm3d_0 = (SoilModel3DData) dof_data[0];
                for (DOF dof : fenet.getDOFs()) {
                    if (dof.number > 0) {
                        SoilModel3DData sm3d = (SoilModel3DData) dof_data[dof.number];
                        try {
                            sm3d.layerValues = sm3d_0.clone().layerValues;
                            if (sm3d.layerValues.size() > 1) {
                                Collections.sort(sm3d.layerValues);
                            }
                            sm3d.update(time);
                        } catch (CloneNotSupportedException ex) {
                            Logger.getLogger(SedimentModel2D.class.getName()).log(Level.SEVERE, null, ex);
                        }
                    }
                }
            } else {
                for (DOF dof : fenet.getDOFs()) {
                    SoilModel3DData sm3d = (SoilModel3DData) dof_data[dof.number];
                    // *** heilen !
                    sm3d.checkANDcorrect();
                    // *** vergroebern !
                    if (coarsen)
                        sm3d.layerValues = sm3d.getCoarsenedLayerValuesStack();

                    sm3d.update(time);
                }
            }
        } catch (IOException ex) {
            Logger.getLogger(SedimentModel2D.class.getName()).log(Level.SEVERE, null, ex);
        }
    }

    public void writeSoilModel3DData2CVS() {
        writeSoilModel3DData2CVS(true);
    }

    public void writeSoilModel3DData2CVS(boolean coarsen) {
        Path path = FileSystems.getDefault().getPath(sedimentdat.xferg_name);
        // call getParent() to get parent path
        Path parentPath = path.getParent();
        Path confDir = FileSystems.getDefault().getPath(parentPath.toString() + "/" + (int) (time * morphFactor) + "/");
        // if the sub-directory doesn't exist then create it
        if (Files.notExists(confDir)) {
            try {
                Files.createDirectory(confDir);
            } catch (IOException e) {
                e.printStackTrace();
            }
        }

        // create file-in-subdirectory path
        Path outPath = FileSystems.getDefault().getPath(confDir.toString() + "/soilModel3DData.csv");
        try (BufferedWriter writer = Files.newBufferedWriter(outPath, Charset.defaultCharset(),
                StandardOpenOption.CREATE)) {
            writer.write("nodenumber ; x ; y ; " + SoilModel3DData.LayerValues.getASCIIHeaderLine());
            for (DOF dof : fenet.getDOFs()) {
                final int nr = dof.number;
                SoilModel3DData sm3d = (SoilModel3DData) dof_data[nr];

                // *** heilen !
                sm3d.checkANDcorrect();
                // *** vergroebern !
                if (coarsen)
                    sm3d.layerValues = sm3d.getCoarsenedLayerValuesStack();

                double lastLayerZ = Double.NaN;
                boolean firstLayer = true;
                for (SoilModel3DData.LayerValues layer : sm3d.layerValues) { // Tiefste zu erst, hoechste zu letzte
                    if (firstLayer) {
                        writer.write("\n" + nr + " ; " + dof.x + " ; " + dof.y + " ; " + layer.toString());
                        firstLayer = false;
                    } else {
                        if (!(Math.abs(layer.zl - lastLayerZ) < Double.MIN_NORMAL * 128)) // wenn die Schicht nicht
                                                                                          // doppelt ist
                            writer.write("\n" + nr + " ; " + dof.x + " ; " + dof.y + " ; " + layer.toString());
                    }
                    lastLayerZ = layer.zl;
                }
            }
            writer.flush();
        } catch (IOException ex) {
            Logger.getLogger(SedimentModel2D.class.getName()).log(Level.SEVERE, null, ex);
        }
    }

    public void writeSoilModel3DData2AVSUCD() {
        Path path = FileSystems.getDefault().getPath(sedimentdat.xferg_name);
        // call getParent() to get parent path
        Path parentPath = path.getParent();
        Path confDir = FileSystems.getDefault().getPath(parentPath.toString() + "/" + (int) (time * morphFactor) + "/");
        // if the sub-directory doesn't exist then create it
        if (Files.notExists(confDir)) {
            try {
                Files.createDirectory(confDir);
            } catch (IOException e) {
                e.printStackTrace();
            }
        }

        // create file-in-subdirectory path
        Path outPathVolume = FileSystems.getDefault().getPath(confDir.toString() + "/soilModel3DVolume.inp");
        Path outPathLayer = FileSystems.getDefault().getPath(confDir.toString() + "/soilModel3DLayer.inp");
        try (BufferedWriter writerVolume = Files.newBufferedWriter(outPathVolume, Charset.defaultCharset(),
                StandardOpenOption.CREATE);
                BufferedWriter writerLayer = Files.newBufferedWriter(outPathLayer, Charset.defaultCharset(),
                        StandardOpenOption.CREATE)) {

            // String headVolume = punktzahl + " " + prismenzahl + " " + punktzahl + " 0 0";
            // String headLayer = punkte_.size() + " " + dreiecke_.size() + " " +
            // punkte_.size() + " 0 0";
            //
            //
            // for (DOF dof : fenet.getDOFs()) {
            // int nr = dof.number;
            // SoilModel3DData sm3d = (SoilModel3DData) dof_data[nr];
            //// *** Reihenfolge ggf. heilen !
            // if (sm3d.layerValues.size() > 1) {
            // Collections.sort(sm3d.layerValues);
            // }
            //// *** Reihenfolge geheilen !
            // for (SoilModel3DData.LayerValues layer : sm3d.layerValues) { // Tiefste zu
            // erst, hoechste zu letzte
            // writerVolume.write("\n" + nr + ";" + layer.toString());
            // }
            // }
            writerVolume.flush();
            writerLayer.flush();
        } catch (IOException ex) {
            Logger.getLogger(SedimentModel2D.class.getName()).log(Level.SEVERE, null, ex);
        }
    }

    /**
     * initialisiert die Sedimentkonzentration mit einem konstanten Wert
     * Tiefen aus den DOFs
     * 
     * @param initalvalue
     * @return
     */
    public double[] constantInitialSolution(double initalvalue) {
        System.out.println("\tSet initial value " + initalvalue + " [g/l]");

        DOF[] dof = fenet.getDOFs();

        for (int i = 0; i < fenet.getNumberofDOFs(); i++) {
            dof_data[i].z = dof[i].z;
            dof_data[i].sC = initalvalue / PhysicalParameters.RHO_SEDIM;
        }

        synchronizeInitialState(time, false, false);

        return null;
    }

    /**
     * Read the start solution from file
     * 
     * @param sedimentergPath file with simulation results
     * @param record          record in the file
     * @return the vector of start solution
     * @throws java.lang.Exception
     */
    public void initialSolutionFromTicadErgFile(String sedimentergPath, int record) throws Exception {

        System.out.println("\tRead inital values from result file " + sedimentergPath);
        // erstes Durchscannen
        File sysergFile = new File(sedimentergPath);
        try (FileInputStream stream = new FileInputStream(sysergFile);
                DataInputStream inStream = new DataInputStream(stream)) {

            // Kommentar lesen, bis ASCII-Zeichen 7 kommt
            int c;
            do {
                c = inStream.readByte();
            } while (c != 7);
            // Ende Kommentar

            // Anzahl Elemente, Knoten und Rand lesen
            int anzKnoten = inStream.readInt();
            if (fenet.getNumberofDOFs() != anzKnoten) {
                System.out.println("Die Datei mit den Startwerten hat eine andere Anzahl von Knoten");
                System.exit(1);
            }
            int anzr = inStream.readInt();
            int anzElemente = inStream.readInt();

            // Ueberlesen folgende Zeilen
            inStream.skip(9 * 4);

            // Ergebnismaske lesen und auswerten
            final int ergMaske = inStream.readInt();
            final int anzWerte = TicadIO.ergMaskeAuswerten(ergMaske);

            final boolean None_gesetzt = ((ergMaske & TicadIO.HRES_NONE) == TicadIO.HRES_NONE);
            final boolean Pos_gesetzt = ((ergMaske & TicadIO.HRES_POS) == TicadIO.HRES_POS);
            final boolean Z_gesetzt = ((ergMaske & TicadIO.HRES_Z) == TicadIO.HRES_Z);
            final boolean V_gesetzt = ((ergMaske & TicadIO.HRES_V) == TicadIO.HRES_V);
            final boolean Q_gesetzt = ((ergMaske & TicadIO.HRES_Q) == TicadIO.HRES_Q);
            final boolean C_gesetzt = ((ergMaske & TicadIO.HRES_H) == TicadIO.HRES_H);
            final boolean D50_gesetzt = ((ergMaske & TicadIO.HRES_SALT) == TicadIO.HRES_SALT);
            final boolean DUNEHight_gesetzt = ((ergMaske & TicadIO.HRES_EDDY) == TicadIO.HRES_EDDY);
            final boolean DUNELength_gesetzt = ((ergMaske & TicadIO.HRES_SHEAR) == TicadIO.HRES_SHEAR);
            final boolean V_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_V_SCAL) == TicadIO.HRES_V_SCAL);
            final boolean Q_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_Q_SCAL) == TicadIO.HRES_Q_SCAL);
            final boolean POROSITY_gesetzt = ((ergMaske & TicadIO.HRES_AH) == TicadIO.HRES_AH);

            inStream.readInt();

            // Elemente, Rand und Knoten Ueberlesen
            inStream.skip((anzElemente * 4L + anzr + 3L * anzKnoten) * 4L); // 4 Bytes je float und int

            // bis zum record-Satz springen
            inStream.skip((4L + anzKnoten * anzWerte * 4L) * record);

            @SuppressWarnings("unused")
            float t = inStream.readFloat();
            for (int i = 0; i < fenet.getNumberofDOFs(); i++) {
                if (!Z_gesetzt)
                    dof_data[i].z = fenet.getDOF(i).z;

                if (None_gesetzt)
                    inStream.skip(4);

                if (Pos_gesetzt)
                    inStream.skip(8); // HRES_POS: 2 float (x, y)

                if (Z_gesetzt) {
                    dof_data[i].z = inStream.readFloat();
                    CurrentModel2DData currentdata = CurrentModel2DData.extract(fenet.getDOF(i));
                    currentdata.setBottomLevel(dof_data[i].z);
                }

                if (V_gesetzt) // Sedimenttransportrate
                    inStream.skip(8);

                if (Q_gesetzt) // nicht gesetzt
                    inStream.skip(8);

                if (C_gesetzt) {
                    dof_data[i].sC = inStream.readFloat() / PhysicalParameters.RHO_SEDIM;
                }

                if (D50_gesetzt) {
                    dof_data[i].d50 = inStream.readFloat() / 1000.;
                }

                if (DUNEHight_gesetzt)
                    dof_data[i].duneHeight = Math.max(0., inStream.readFloat());

                if (DUNELength_gesetzt) {
                    dof_data[i].duneLengthX = inStream.readFloat();
                    dof_data[i].duneLengthY = inStream.readFloat();
                }

                if (V_SCAL_gesetzt)
                    inStream.skip(4);

                if (Q_SCAL_gesetzt)
                    inStream.skip(4);

                if (POROSITY_gesetzt)
                    dof_data[i].porosity = inStream.readFloat() / 100.;
            }
            // ohne Konzentration in der Datei: Gleichgewichtskonzentration verwenden
            synchronizeInitialState(time, !C_gesetzt, POROSITY_gesetzt);
        }
    }

    /**
     * the method initialConcentrationFromSysDat read the datas for sC from a
     * sysdat-file named filename
     * 
     * @param filename name of the file to be open
     * @param time
     * @return
     * @throws java.lang.Exception
     */
    // private final void readConcentrationDat(String filename) {
    public void initialConcentrationFromSysDat(String filename, double time) throws Exception {
        this.time = time;
        int knoten_nr;
        for (DOF d : fenet.getDOFs())
            dof_data[d.number].z = d.z;

        double skonc;

        String line;

        try {
            FileIO systemfile = new FileIO();
            systemfile.fopen(filename, FileIO.input, 'C');

            System.out.println("\tReading Concentration-File (in TiCAD-System.Dat-Format): " + filename);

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

            if (rand_knoten < 0 || rand_knoten > 10000000 || gebiets_knoten < 0 || gebiets_knoten > 10000000)
                throw new Exception("Fehler");

            // System.out.println(""+rand_knoten+" "+gebiets_knoten);

            // Knoten einlesen
            int p_count = 0;
            while (p_count < (rand_knoten + gebiets_knoten)) {
                line = systemfile.freadLine();
                strto = new StringTokenizer(line, " \t\n\r\f,");

                // System.out.println(""+line+"\n");
                if (!line.startsWith("C")) {
                    knoten_nr = Integer.parseInt(strto.nextToken());
                    strto.nextToken();
                    strto.nextToken();
                    try {
                        skonc = Double.parseDouble(strto.nextToken()) / PhysicalParameters.RHO_SEDIM;
                    } catch (NumberFormatException ex) {
                        skonc = Double.NaN;
                    }

                    if (Double.isNaN(skonc) || skonc < 0) {

                        System.out.println("");

                        System.out.println(
                                "********************************       ERROR         ***********************************");
                        System.out.println("Invalid skonc-value (skonc=NaN or skonc<0.0) in Concentration-File: <"
                                + filename + "> node number <" + p_count + ">");
                        System.out.println("To correct this problem ensure that node nr <" + p_count
                                + "> has a correct floating point (greater zero)");
                        System.out.println("Concentration  value");
                        System.out.println(
                                "*****************************************************************************************");
                        System.out.println("");
                        System.exit(0);
                    }
                    DOF dof = fenet.getDOF(knoten_nr);
                    SedimentModel2DData.extract(dof).sC = skonc;
                    dof_data[knoten_nr].z = dof.z;
                    dof_data[knoten_nr].sC = skonc;

                    p_count++;
                }

            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der Sedimentkonzentration-Datei!");
            System.exit(0);
        }

        synchronizeInitialState(time, false, false);

    }

    /**
     * the method readConcentrationFromJanetBin read the datas for sC
     * from a JanetBinary-file named filename
     * 
     * @param filename name of the file to be open
     * @param time
     * @return
     * @throws java.lang.Exception
     */
    public void initialConcentrationFromJanetBin(String filename, double time) throws Exception {
        this.time = time;
        for (DOF d : fenet.getDOFs())
            dof_data[d.number].z = d.z;
        @SuppressWarnings("unused")
        int anzAttributes = 0;
        double skonc;

        boolean hasValidValues = true;
        int nr;
        @SuppressWarnings("unused")
        short status, kennung;
        @SuppressWarnings("unused")
        int anzPolys, anzEdges, anzPoints = 0, pointsize, trisize, swapMode;
        @SuppressWarnings("unused")
        short sets;
        @SuppressWarnings("unused")
        boolean active, protectBorder, protectConstraints, noPolygon, inPolygon, makeHoles, processFlagsActive;
        @SuppressWarnings("unused")
        boolean noZoom, inZoom, noActive, processActive, processSelected, inPolygonProp, inZoomProp, protectInnerPoints;
        @SuppressWarnings("unused")
        boolean noSelected, closed;
        @SuppressWarnings("unused")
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

            if (version < 1.79)
                read_status_byte = true;

            System.out.println("\tRead Concentration-File from " + filename);

            // zunaechst den FileHeader lesen
            boolean writePointNumbers = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writePointAttributes = bin_in.fbinreadboolean();
            anzAttributes = bin_in.fbinreadint();
            boolean writePointStatus = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeConstraintPolygons = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeConstraintEdges = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElements = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElementNumbers = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElementKennung = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeAlphaTestRadius = bin_in.fbinreadboolean();

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitetr mit diskreten Kantentiefen vor??
            @SuppressWarnings("unused")
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers)
                        nr = bin_in.fbinreadint();
                    else
                        nr = i;

                    // x,y,s lesen
                    bin_in.fbinreaddouble();
                    bin_in.fbinreaddouble();
                    skonc = bin_in.fbinreaddouble() / PhysicalParameters.RHO_SEDIM;

                    // Plausibilitaetskontrolle
                    if (Double.isNaN(skonc) || skonc < 0.)
                        hasValidValues = false;

                    DOF dof = fenet.getDOF(nr);
                    SedimentModel2DData.extract(dof).sC = skonc;
                    dof_data[nr].z = dof.z;
                    dof_data[nr].sC = skonc;

                    // Status-Flag lesen
                    if (writePointStatus)
                        bin_in.fbinreadshort();

                }

                // Abbruch, wenn Netz nicht ok!
                if (!hasValidValues) {
                    System.out.println("***                     WARNUNG                       ***");
                    System.out.println("***   Ueberpruefen Sie die Konzentration-Werte des   ***");
                    System.out.println("***   Konzentrationnetzes. Das verwendetet Netz hat      ***");
                    System.out.println("***   Knoten mit negativen oder nicht definierten     ***");
                    System.out.println("***   Konzentrationen!                       ***");
                    System.out.println("***   Die Simulation wird nicht fortgesetzt                 ***");
                    System.exit(0);
                }

            } else
                System.out.println("system und concentration.jbf different number of nodes");
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der Sedimentkonzentration-Datei!");
            System.exit(0);
        }

        synchronizeInitialState(time, false, false);

    }

    private double estimateCourantTimeStepFromState() {
        // Setzt u.a. u_bank/v_bank fuer die initiale Courant-Abschaetzung.
        setBoundaryConditions();

        double tsMin = Double.MAX_VALUE;

        for (FElement element : fenet.getFElements()) {
            final Current2DElementData eleCurrentData = element_currentdata[element.number];
            if (eleCurrentData == null || eleCurrentData.isDry) {
                continue;
            }

            final FTriangle ele = (FTriangle) element;

            double morph_x = 0.;
            double morph_y = 0.;
            for (int j = 0; j < 3; j++) {
                final SedimentModel2DData smd = dof_data[ele.getDOF(j).number];
                morph_x += 1. / 3. * smd.u_bank;
                morph_y += 1. / 3. * smd.v_bank;
            }

            // Noch kein Zeitschritt gelaufen: vereinfachte Initial-Approximation.
            final double lambda_x = morph_x;
            final double lambda_y = morph_y;

            final double lambda_mean = Math.hypot(lambda_x, lambda_y);
            if (lambda_mean > FTriangle.minV) {
                final double tau_z = 0.5 * ele.getVectorSize(lambda_x, lambda_y) / lambda_mean;
                if (Double.isFinite(tau_z) && tau_z > 0.) {
                    tsMin = Math.min(tsMin, tau_z);
                }
            }

            final double current_mean = Math.hypot(eleCurrentData.u_mean, eleCurrentData.v_mean);
            if (current_mean > FTriangle.minV) {
                final double tauC = 0.5 * eleCurrentData.elementsize / current_mean;
                if (Double.isFinite(tauC) && tauC > 0.) {
                    tsMin = Math.min(tsMin, tauC);
                }
            }

            final double morph_mean = Math.hypot(morph_x, morph_y);
            if (morph_mean > FTriangle.minV) {
                final double tau_d50 = 0.5 * ele.getVectorSize(morph_x, morph_y) / morph_mean;
                if (Double.isFinite(tau_d50) && tau_d50 > 0.) {
                    tsMin = Math.min(tsMin, tau_d50);
                }
            }
        }

        return tsMin < Double.MAX_VALUE ? tsMin : INITIAL_MAX_TIMESTEP;
    }

    // ------------------------------------------------------------------------
    // ElementApproximation
    // ------------------------------------------------------------------------
    @Override
    public final double ElementApproximation(FElement element) {

        double timeStep = Double.POSITIVE_INFINITY;

        final Current2DElementData eleCurrentData = element_currentdata[element.number];
        SedimentElementData eleSedimentData = element_data[element.number];
        final FTriangle ele = (FTriangle) element;

        // ===== Einmaliges Vorladen der drei Knoten-Datenobjekte =====
        final DOF[] dofs = element.getDOFs();
        final SedimentModel2DData[] smds = { dof_data[dofs[0].number], dof_data[dofs[1].number],
                dof_data[dofs[2].number] };
        final CurrentModel2DData[] cmds = { dof_currentdata[dofs[0].number], dof_currentdata[dofs[1].number],
                dof_currentdata[dofs[2].number] };
        // ============================================================

        if (!eleCurrentData.isDry) {

            final double[][] koeffmat = ele.getkoeffmat();

            final double[] terms_C = new double[3];
            final double[] terms_z = new double[3];

            // Current - verschwenkt
            double u_mean = 0.;
            double v_mean = 0.;

            double porosity_mean = 0.;

            final double astx = eleCurrentData.astx;
            final double asty = eleCurrentData.asty;

            // sediment
            double dskoncdx = 0.;
            double dskoncdy = 0.;
            double dzdx = 0.; // Tiefeableitung nach x
            double dzdy = 0.; // Tiefeableitung nach y

            double dQxdx = 0.; // Ableitung des totalen Sedimenttransportes
            double dQydy = 0.;

            double eleSed = 1.; // Indikator ob in diesem Element ein Knoten teiltrocken ist
            double morph_x = 0.;
            double morph_y = 0.;
            // Stabilisierungsgeschwindigkeit der Exnergleichung: Bodenwanderung nur aus dem Geschiebe,
            // dazu die vom Bodenverlauf unabhaengige Schwebstoffgeschwindigkeit u*C/(1-n)
            double morphB_x = 0., morphB_y = 0.; // Geschiebeanteil von u_bank
            double susp_x = 0., susp_y = 0.;     // u*C/(1-n)
            double dQbxdx = 0., dQbydy = 0.;     // Divergenz des Geschiebetransports

            // compute element derivations
            // -------------------------------------------------------------------
            for (int j = 0; j < 3; j++) {
                final SedimentModel2DData smd = smds[j];
                final CurrentModel2DData cmd = cmds[j];

                porosity_mean += smd.porosity / 3.;

                dzdx += smd.z * koeffmat[j][1];
                dzdy += smd.z * koeffmat[j][2];

                u_mean += 1. / 3. * smd.u; // Transportgeschwindigkeit des Schwebstoffs (gedreht)
                v_mean += 1. / 3. * smd.v;

                dskoncdx += smd.sC * koeffmat[j][1];
                dskoncdy += smd.sC * koeffmat[j][2];


                morph_x += 1. / 3. * smd.u_bank; // mittlere Geschwindigkeit mit der sich Sedimentpakete bewegen
                morph_y += 1. / 3. * smd.v_bank;

                morphB_x += 1. / 3. * smd.bedloadVector[0] / (1. - smd.porosity) / Math.max(cmd.totaldepth, 0.1) * cmd.wlambda;
                morphB_y += 1. / 3. * smd.bedloadVector[1] / (1. - smd.porosity) / Math.max(cmd.totaldepth, 0.1) * cmd.wlambda;
                susp_x += 1. / 3. * smd.sC * smd.u / (1. - smd.porosity) * cmd.wlambda;
                susp_y += 1. / 3. * smd.sC * smd.v / (1. - smd.porosity) * cmd.wlambda;
                dQbxdx += smd.bedloadVector[0] * koeffmat[j][1];
                dQbydy += smd.bedloadVector[1] * koeffmat[j][2];

                dQxdx += smd.qTotal_x * koeffmat[j][1];
                dQydy += smd.qTotal_y * koeffmat[j][2];

                // Indikator fuer teiltrockene Elemente bestimmen
                eleSed *= cmd.wlambda;

            } // end for

            eleSedimentData.dzdx = dzdx;
            eleSedimentData.dzdy = dzdy;
            // caculate Bottomslope
            final double bs2 = dzdx * dzdx + dzdy * dzdy; // bs2 = (tan(beta))**2 bzw. beta = Math.atan(Math.sqrt(dzdx * dzdx + dzdy * dzdy))
            final double bs = Math.sqrt(bs2);
            final double bottomslope = bs + 1.;
            eleSedimentData.bottomslope = bottomslope;

            final double slope_norm = 2 * bs / (bs2 + 1); // zur Berechnung des gravitationellen Transportes

            // Divergenz des totalen Transports [m/s Feststoff]
            final double dQgd = dQxdx + dQydy;

            // implizite Bodenwanderung nur aus der Divergenz des Geschiebetransports
            final double dQbd = dQbxdx + dQbydy;
            double lambda_x = -1. / (1. - porosity_mean) * dQbd * dzdx / bs2;
            double lambda_y = -1. / (1. - porosity_mean) * dQbd * dzdy / bs2;
            final double uG = 1.E-7;
            final double oG = 1.E-6;
            if (bs2 < oG) {
                if (bs2 > uG) { // Morphen: stetiger Uebergang von 0 bei uG auf das Gewicht bs / (bs2 + 0.25) des steileren Bereichs bei oG
                    final double lambda = (bs2 - uG) / (oG - uG) * bs / (bs2 + 0.25);
                    lambda_x = lambda * lambda_x + (1 - lambda) * morphB_x;
                    lambda_y = lambda * lambda_y + (1 - lambda) * morphB_y;
                } else {
                    lambda_x = morphB_x;
                    lambda_y = morphB_y;
                }
            } else {
                double lambda = bs / (bs2 + 0.25); // 1 bei bs=0,5
                // Aggressives Abklingen ab dem natuerlichen Schuettwinkel (ca. 31° -> bs = 0.6)
                final double bs_crit = 0.6;
                if (bs > bs_crit) {
                    // Exponentieller Abfall Richtung 0 fuer alles was steiler als 31° ist
                    lambda = lambda * Math.exp(-(bs - bs_crit) * 4.0);
                }
                lambda_x = lambda * lambda_x + (1 - lambda) * morphB_x;
                lambda_y = lambda * lambda_y + (1 - lambda) * morphB_y;
            }
            lambda_x = (lambda_x * eleSed + (1 - eleSed) * morphB_x) + susp_x;
            lambda_y = (lambda_y * eleSed + (1 - eleSed) * morphB_y) + susp_y;


            final double current_mean = Math.sqrt(u_mean*u_mean + v_mean*v_mean);
            double localResC = 0., localResZTransport = 0.;

            double nu_sed = 0.;

            // Elementfehler berechnen
            for (int j = 0; j < 3; j++) {
                final SedimentModel2DData smd = smds[j];
                final CurrentModel2DData cmd = cmds[j];

                terms_C[j] = (smd.u * dskoncdx + smd.v * dskoncdy)
                // in timeStep - stoert die Fehlerkorrektur
                // - smd.sedimentSource
                ;
                localResC += 1. / 3. * (smd.dsCdt + terms_C[j]) * cmd.wlambda; // mean local elementresiduum

                terms_z[j] = -1. / (1. - smd.porosity) * (dQgd < 0 ? dQgd * cmd.wlambda : dQgd);
                localResZTransport += 1. / 3. * (smd.dzTransportdt + terms_z[j]); // mean local elementresiduum
                // fuer gravitioneller Transport, herunter rollern mit max. wc/4 inklusive Projektion in die Ebene
                nu_sed += Math.sqrt(smd.wc / 4.0 * smd.d50 * slope_norm * smd.bedload) * smd.lambda / 3.;
            }
            final double lambda_mean = Math.sqrt(lambda_x*lambda_x + lambda_y*lambda_y);
            final double tau_z;
            if (lambda_mean > FTriangle.minV) {
                tau_z = 0.5 * ele.getVectorSize(lambda_x, lambda_y) / lambda_mean;
                timeStep = Math.min(timeStep, tau_z);
            } else
                tau_z = 0.;

            final double tauC;
            if (current_mean > FTriangle.minV) {
                tauC = 0.5 * eleCurrentData.elementsize / current_mean;
                timeStep = Math.min(timeStep, tauC);
            } else
                tauC = 0.;

            final double morph_mean = Math.sqrt(morph_x*morph_x + morph_y*morph_y);
            if (morph_mean > FTriangle.minV) { // Zeitschrittbegrenzung mit der Geschwindigkeit der Sedimentpakete
                final double tau_d50 = 0.5 * ele.getVectorSize(morph_x, morph_y) / morph_mean;
                timeStep = Math.min(timeStep, tau_d50);
            }

            // ----------------------------------------------------------------
            // Fehlerkorrektur Z: Begrenzung im Element, die Summe (Feststoff) ueber die drei Knoten bleibt null
            // ----------------------------------------------------------------
            final double[] corrZ = new double[3];
            {
                double corrNeg = 0., corrPos = 0.;
                for (int j = 0; j < 3; j++) {
                    final SedimentModel2DData smd = smds[j];
                    double sj = -tau_z * (koeffmat[j][1] * lambda_x + koeffmat[j][2] * lambda_y) * localResZTransport
                            * ele.area / 3. * (1. - porosity_mean);
                    sj *= smd.lambda * ((sj < 0.)
                            // Boden will aufwachsen: nicht an trockenen Knoten; ist der Knoten der hoechste im Patch
                            // und der Sedimenttransport fast 0, soll er durch die Fehlerkorrektur nicht weiter wachsen
                            ? cmds[j].wlambda * (smd.isHighest ? smd.lambdaQs : 1.)
                            // Boden will erodieren: ist der Knoten der tiefste im Patch und der Sedimenttransport
                            // fast 0, soll er durch die Fehlerkorrektur nicht weiter erodieren
                            : (smd.isDeepest ? smd.lambdaQs : 1.));
                    corrZ[j] = sj;
                    if (sj < 0.)
                        corrNeg += sj;
                    else
                        corrPos += sj;
                }
                // beide Vorzeichenseiten auf die kleinere Menge kuerzen -> es wird nur umverteilt
                final double corrMin = Math.min(-corrNeg, corrPos);
                for (int j = 0; j < 3; j++) {
                    corrZ[j] = (corrMin > 0.)
                            ? corrZ[j] * corrMin / ((corrZ[j] < 0.) ? -corrNeg : corrPos) / (1. - smds[j].porosity)
                            : 0.;
                }
            }

            // ----------------------------------------------------------------
            // volumentreue Verteilung der Elementdivergenz auf die Knoten:
            // area*dQgd [m3/s Feststoff] verlaesst das Element (> 0 Erosion, < 0 Ablagerung) und wird vollstaendig
            // auf die drei Knoten verteilt. Gewichte: Massenmatrix mit dem Austauschfaktor gl (Gefaelle, Transport,
            // Benetzung), normiert auf Summe 1; Erosion zusaetzlich mit lambda (Material ueber dem
            // nichterodierbaren Horizont), Ablagerung mit wlambda (nicht an trockenen Knoten)
            // ----------------------------------------------------------------
            final double[] zShare = new double[3];
            {
                final boolean deposition = dQgd < 0;
                double shareSum = 0.;
                for (int j = 0; j < 3; j++) {
                    final SedimentModel2DData smd = smds[j];
                    double share = 0.;
                    for (int l = 0; l < 3; l++) {
                        double gl = 1.;
                        if (l != j) {
                            if (deposition) {
                                if (smds[l].z > smd.z) { // abgelegener Knoten liegt unterhalb
                                    gl = cmds[j].wlambda * smds[l].lambdaQs
                                            * Math.max(0., 1. - (smds[l].z - smd.z) / ele.distance[l][j]);
                                }
                            } else {
                                if (!(smds[l].z > smd.z)) { // abgelegener Knoten liegt oberhalb
                                    gl = smd.lambdaQs * smds[l].lambda
                                            * Math.max(0., 1. - (smd.z - smds[l].z) / ele.distance[l][j]);
                                }
                            }
                        }
                        share += ((l == j) ? 1. / 6. : 1. / 12.) * gl * (deposition ? cmds[l].wlambda : 1.);
                    }
                    if (!deposition)
                        share *= smd.lambda;
                    zShare[j] = share;
                    shareSum += share;
                }
                if (shareSum > 1.E-12) {
                    for (int j = 0; j < 3; j++)
                        zShare[j] = ele.area * dQgd * zShare[j] / shareSum / (1. - smds[j].porosity);
                } else { // kein Knoten kann aufnehmen bzw. abgeben
                    zShare[0] = zShare[1] = zShare[2] = 0.;
                }
            }

            // ----------------------------------------------------------------
            // Spiralstroemung: Transport der literaturueblichen, vorzeichenbehafteten
            // Intensitaet I [m/s]. Es wird die tiefenkonservative Gleichung
            // d(h I)/dt + div(h u I) = div(h D grad(I)) + h (I_e-I)/T_a
            // in ihrer mit der Kontinuitaetsgleichung aequivalenten Form geloest.
            // Die Zusatzschubspannung wird erst nach der Relaxation aus I bestimmt.
            // Im 3D-Fall ist das bodennahe Verschwenken aufgeloest und bleibt hier 0.
            // ----------------------------------------------------------------
            if (!basedOnCurrentModel3D && eleCurrentData.iwatt == 0) {
                // Gradienten des Geschwindigkeitsfeldes im Element fuer die Stromlinienkruemmung
                double dudx = 0., dudy = 0., dvdx = 0., dvdy = 0.;
                for (int l = 0; l < 3; l++) {
                    dudx += cmds[l].u * koeffmat[l][1];
                    dudy += cmds[l].u * koeffmat[l][2];
                    dvdx += cmds[l].v * koeffmat[l][1];
                    dvdy += cmds[l].v * koeffmat[l][2];
                }

                double secUMeanX = 0., secUMeanY = 0.;
                for (int l = 0; l < 3; l++) {
                    secUMeanX += cmds[l].u / 3.;
                    secUMeanY += cmds[l].v / 3.;
                }
                double dIdx = 0., dIdy = 0.;
                for (int l = 0; l < 3; l++) {
                    dIdx += smds[l].secI * koeffmat[l][1];
                    dIdy += smds[l].secI * koeffmat[l][2];
                }
                final double secUMean = Math.hypot(secUMeanX, secUMeanY);
                final double uGradI = secUMeanX * dIdx + secUMeanY * dIdy;
                final double lEle = Math.sqrt(2. * ele.area);
                // Stabilisierung nur auf u.grad(I): Stromliniendiffusion (kein konsistentes SUPG mit vollem Residuum)
                final double supgTau = (secUMean > 1.E-6) ? 0.5 * lEle / secUMean : 0.;

                for (int j = 0; j < 3; j++) {
                    final SedimentModel2DData smd = smds[j];
                    final CurrentModel2DData cmd = cmds[j];
                    // I_e = h |u| / R_s ganz aus Knotenwerten (Tiefe und Geschwindigkeit), nur die
                    // Geschwindigkeitsgradienten sind (P1) im Element konstant:
                    // |u|^3 * kappa_s = u^2 dv/dx - u v (du/dx - dv/dy) - v^2 du/dy, also
                    // I_e = h |u| kappa_s = h * Zaehler / |u|^2
                    final double cvNode = cmd.cv;
                    final double curvatureNumerator = cmd.u * cmd.u * dvdx
                            - cmd.u * cmd.v * (dudx - dvdy) - cmd.v * cmd.v * dudy;
                    final double iEquilibrium = (cmd.totaldepth > 0.1 && cvNode > 1.E-6)
                            ? cmd.totaldepth * curvatureNumerator / (cvNode * cvNode) : 0.;
                    final double uGradN = secUMeanX * koeffmat[j][1] + secUMeanY * koeffmat[j][2];
                    final double secRes = (uGradI / 3. + supgTau * uGradN * uGradI) * ele.area;
                    // (1/h) div(h D grad(I)) in konservativer Form wie in der Schwebstoffgleichung:
                    // Elementmitteltiefe depth_mean im Fluss, Knotentiefe im Nenner, daher kein advektionsartiger
                    // Korrekturterm (1/h) grad(h).D grad(I). h*I-erhaltend, da dieser Block nur in voll nassen
                    // Elementen (iwatt == 0) gerechnet wird.
                    final double secDiffRes = -eleCurrentData.depth_mean / Math.max(cmd.totaldepth, CurrentModel2D.WATT)
                            * (koeffmat[j][1] * astx * dIdx + koeffmat[j][2] * asty * dIdy) * cmd.wlambda * ele.area;
                    synchronized (smd) {
                        // eigener Knotenbeitrag * area/3; Division durch lumpedMass = Summe(area/3)
                        // ergibt am Knoten das flaechengemittelte I_e.
                        smd._secIe += iEquilibrium * ele.area / 3.;
                        smd._secRes += secRes;
                        smd._secDiffRes += secDiffRes;
                        smd._secWet = true;
                    }
                }
            }

            for (int j = 0; j < 3; j++) {
                SedimentModel2DData smd = smds[j];
                final CurrentModel2DData cmd = cmds[j];

                // Fehlerkorrektur C
                double result_SKonc_i = -tauC * (koeffmat[j][1] * u_mean + koeffmat[j][2] * v_mean) * localResC * ele.area;
                // Diffusionsterm (1/h) ∇⋅(h D ∇c). Der Anteil wird getrennt
                // akkumuliert: In der totalen Exnerbilanz gehoert dazu der
                // horizontale Fluss q_s,diff = -h D ∇c. Dessen Divergenz hebt die
                // gleichzeitige Aenderung des Schwebstoffspeichers h*c auf.
                // Konservative Form mit der Elementmitteltiefe depth_mean im Fluss und der Knotentiefe h_j
                // im Nenner: Summe_j h_j * Beitrag_j = 0 (h*c-erhaltend) in voll nassen Elementen. In
                // teilnassen Elementen (h < WATT) heben sich h_j und max(h_j, WATT) nicht auf, dazu kommt
                // wlambda je Knoten: dort nicht exakt erhaltend.
                final double resultCDiffusion_i = -eleCurrentData.depth_mean / Math.max(cmd.totaldepth, CurrentModel2D.WATT)
                        * (koeffmat[j][1] * astx * dskoncdx + koeffmat[j][2] * asty * dskoncdy) * cmd.wlambda * ele.area;
                result_SKonc_i += resultCDiffusion_i;

                // d50: keine Transport- und keine Glaettungsgleichung, nur die gewoehnliche Differentialgleichung am
                // Knoten in timeStep (Quellterm d50Source)

                // Fehlerkorrektur Z: siehe corrZ (im Element begrenzt, Summe null)

                // gravitioneller Transport, herunter rollern mit max. wc/4 inklusive Projektion in die Ebene:
                // die Diffusion -(grad(phi_j) * grad(z)) * nu_sed * area als Kantenfluesse; der abgebende Knoten
                // begrenzt mit seinem lambda, die Summe (Feststoff) ueber die drei Knoten bleibt null
                double result_Z_i = 0.;
                for (int l = 0; l < 3; l++) {
                    if (l == j)
                        continue;
                    final double kjl = -(koeffmat[j][1] * koeffmat[l][1] + koeffmat[j][2] * koeffmat[l][2]) * nu_sed * ele.area;
                    final double fl = kjl * (smds[l].z - smd.z); // > 0: Knoten j gibt ab, < 0: Knoten l gibt ab
                    result_Z_i += fl * ((fl > 0.) ? smd.lambda : smds[l].lambda) * (1. - porosity_mean) / (1. - smd.porosity);
                }
                for (int l = 0; l < 3; l++) {
                    final double vorfak = ele.area * ((l == j) ? 1. / 6. : 1. / 12.);

                    result_SKonc_i -= vorfak * terms_C[l];
                }

                synchronized (smd) {
                    smd.rC += result_SKonc_i;
                    smd.rCDiffusion += resultCDiffusion_i;
                    smd.rZTransport += result_Z_i + zShare[j];

                    smd._bottomslope += bottomslope * ele.area;
                    smd.rZCorrect += corrZ[j];

                    // Test ob der Knoten tiefster / hoester im Patch ist
                    smd._isDeepest &= ((smd.z > smds[(j + 1) % 3].z + smd.bound)
                            && (smd.z > smds[(j + 2) % 3].z + smd.bound));
                    smd._isHighest &= ((smd.z < smds[(j + 1) % 3].z - smd.bound)
                            && (smd.z < smds[(j + 2) % 3].z - smd.bound));
                }

            }
        } else {
            // dry element
            for (int j = 0; j < 3; j++) {
                SedimentModel2DData smd = smds[j];
                synchronized (smd) {
                    smd._bottomslope += eleSedimentData.bottomslope * ele.area;
                }
            }
        }

        return timeStep;
    } // end ElementApproximation

    // ------------------------------------------------------------------------
    // setBoundaryCondition
    // ------------------------------------------------------------------------
    @Override
    public final void setBoundaryCondition(DOF dof, double t) {

        final int i = dof.number;
        SedimentModel2DData smd = dof_data[i];

        final CurrentModel2DData cmd = dof_currentdata[i];

        smd.u = cmd.u;
        smd.v = cmd.v;
        smd.cv = cmd.cv;
        final double tauB = Math.hypot(cmd.tauBx, cmd.tauBy);
        smd.uStar = totalShearVelocity(cmd, tauB);
        smd.tauB = tauB;
        // Rouse-Zahl, einmal je Knoten und Zeitschritt (Relaxationszeit in getSourceSunk, Drehung des Schwebstoffs)
        smd.P = smd.wc / (PhysicalParameters.KARMANCONSTANT * Math.max(smd.uStar, 1e-5));

        // Drehung der Transportgeschwindigkeit des Schwebstoffs durch die Sekundaerstroemung: Mischung der
        // tiefengemittelten Stroemung mit der um delta gedrehten Richtung der Sohlschubspannung (gleicher Betrag cv).
        // Drehwinkel ~ lambda * delta (fuer kleine delta), stets zwischen 0 und delta < 90 Grad, Betrag nahezu erhalten.
        // Die tiefengemittelte Sekundaerstroemung ist null (unten nach innen, oben nach aussen); beim tiefenintegrierten
        // Schwebstofffluss kommt der Anteil lambda = f(P) = 1 - exp(-P) der sohlnahen Ablenkung an: gleichmaessiges
        // Profil (P -> 0) keine, sohlnaher Schwebstoff (P >> 1) volle Ablenkung. Im 3D-Fall ist tau_extra = 0.
        if (!basedOnCurrentModel3D) {
            final double normTauB = Math.hypot(cmd.tauBx, cmd.tauBy);
            if (normTauB > 1.E-4) {
                final double lambda = Math.max(0., 1. - Math.exp(-smd.P));
                smd.u = (1. - lambda) * smd.u + lambda * cmd.tauBx / normTauB * cmd.cv;
                smd.v = (1. - lambda) * smd.v + lambda * cmd.tauBy / normTauB * cmd.cv;
            }
        }

        smd.rC = 0.;
        smd.rCDiffusion = 0.;
        smd.rZTransport = 0.;

        if (smd.bz != null) {
            smd.z = smd.bz.getValue(t);
            smd.d50 = smd.d50init;
            smd.sC = sl.getConcentration(dof);
        } else if (cmd.inflowBoundaryCondition) {
            smd.z = dof.z;
            smd.d50 = smd.d50init;
            smd.sC = sl.getConcentration(dof);
        }

        if (smd.bd50 != null){
            smd.d50 = smd.bd50.getValue(t);
            smd.sC = sl.getConcentration(dof);
        } else if (cmd.inflowBoundaryCondition) {
            smd.d50 = smd.d50init;
            smd.sC = sl.getConcentration(dof);
        }

        extrapolateOpenBoundary(dof, smd, cmd);

        if (smd.maintainedDepth > smd.z && smd.maintainedDepth - 0.001 <= smd.zh
                && cmd.totaldepth > CurrentModel2D.WATT) { // einfache Variante des Baggern // ToDo Die Einschraenkung
                                                           // auf nass Knoten ist DOOF
            final double dredge = (smd.maintainedDepth - smd.z);
            final double lambda = Math.max(0., 1. - dredge / Math.max(smd.bound, smd.duneHeight));
            smd.duneLengthX *= lambda;
            smd.duneLengthY *= lambda;
            smd.duneHeight = Math.max(0., smd.duneHeight - dredge);
            smd.d50 -= Math.min(1., dredge) * (smd.d50 - smd.d50init); // beim Baggern wird die Korngroesze auf die
                                                                       // initiale zurueck verschoben
            smd.z = smd.maintainedDepth;
        }

        // prevention of negative duneHeight
        if (smd.duneHeight <= 0.) {
            smd.duneHeight = 0.;
            smd.duneLengthX = 0.;
            smd.duneLengthY = 0.;
        }
        smd.duneLength = Math.hypot(smd.duneLengthX, smd.duneLengthY);

        if (smd.zh <= smd.z)
            smd.z = smd.zh;
        smd.lambda = Math.min(1, Math.max(0., smd.zh - smd.z) / smd.bound);

        smd.bedloadVector = bl.getLoadVector(dof);
        // Begrenzung des Geschiebetransports auf das, was der Film ueber dem nichterodierbaren Horizont in einem
        // morphologischen Zeitschritt hergibt (unabhaengig von der Transportformel):
        // |q| <= (zh - z) * (1 - porosity) * sqrt(lumpedMass) / (FILM_SAFETY * dt * morphFactor)
        if (currentTimeStep > 0.) {
            final double qNorm = Math.hypot(smd.bedloadVector[0], smd.bedloadVector[1]);
            final double qMax = Math.max(0., smd.zh - smd.z) * (1. - smd.porosity) * Math.sqrt(dof.lumpedMass)
                    / (FILM_SAFETY * currentTimeStep * morphFactor);
            if (qNorm > qMax) {
                final double qFactor = qMax / qNorm;
                smd.bedloadVector[0] *= qFactor;
                smd.bedloadVector[1] *= qFactor;
                smd.bedload *= qFactor;
            }
        }

        if (smd.bconc != null) {
            smd.sC = smd.bconc.getValue(t);
            // smd.dsCdt = smd.bconc.getDifferential(t);
        }

        /* prevention of negative concentration */
        if (smd.sC < 0.)
            smd.sC = 0.;

        smd.sedimentSource = getSourceSunk(dof, smd.sC, sl.getConcentration(dof));

        smd.qsx = smd.sC * smd.u * cmd.totaldepth; // suspendet Load in Richtung der durch die Sekundaerstroemung
                                                   // gedrehten tiefenintegrierten Transportgeschwindigkeit
        smd.qsy = smd.sC * smd.v * cmd.totaldepth;

        // totaler Sedimenttransport
        smd.qTotal_x = (smd.bedloadVector[0] + smd.qsx);
        smd.qTotal_y = (smd.bedloadVector[1] + smd.qsy);

        smd.u_bank = 1. / (1. - smd.porosity) * smd.qTotal_x / Math.max(cmd.totaldepth, 0.1) * cmd.wlambda;
        smd.v_bank = 1. / (1. - smd.porosity) * smd.qTotal_y / Math.max(cmd.totaldepth, 0.1) * cmd.wlambda;

        smd.lambdaQs = Math.min(1., (smd.bedload + Math.hypot(smd.qsx, smd.qsy)) / (1.E-5 * smd.bound));

        // tau = rho * uStar**2
        // uStar = u_mean * 1/7 * (d50/d)**(1/7)
        // tau = rho * 1/49 * (d50/d)**(2/7) * u_mean * u_mean // Solsby
        updateBedDragCoeff(smd, cmd);

    }

    /**
     * Offener Rand ohne Zuflussrandbedingung (z.B. Auslauf mit vorgegebenem Wasserstand): dort ist die Stroemung
     * frei, das Sedimentmodell hat aber keine Vorgabe.
     */
    private static boolean isOpenBoundary(CurrentModel2DData cmd) {
        return cmd.boundary && !cmd.inflowBoundaryCondition && !cmd.closedBoundary;
    }

    /**
     * Extrapolation von Sohle z und Schwebstoffkonzentration sC an offenen Raendern ohne Sedimentrandbedingung,
     * analog zu u, v in CurrentModel2D: der Randwert wird je benetztem Nachbarknoten um ein Zehntel der Differenz
     * an dessen Wert herangezogen (Nachbarn, die selbst extrapoliert werden, mit einem Hundertstel) -> Nullgradient
     * in Normalenrichtung. Bewusst nicht konservativ: was den offenen Rand erreicht, verlaesst das Gebiet; ohne
     * Extrapolation landet der Auslaufknoten auf, weil ihm nur die Elementdivergenz der Innenseite zugeteilt wird.
     * Es wird nur der eigene Knoten geschrieben (parallele Schleife), d50 bleibt unveraendert.
     */
    private void extrapolateOpenBoundary(DOF dof, SedimentModel2DData smd, CurrentModel2DData cmd) {
        if (!isOpenBoundary(cmd) || cmd.totaldepth <= CurrentModel2D.WATT)
            return;
        final boolean extrapolateZ = smd.bz == null;
        final boolean extrapolateC = smd.bconc == null;
        if (!extrapolateZ && !extrapolateC)
            return;
        double z = smd.z;
        double sC = smd.sC;
        for (FElement elem : dof.getFElements()) {
            for (int ll = 0; ll < 3; ll++) {
                if (elem.getDOF(ll) == dof) {
                    for (int ii = 1; ii < 3; ii++) {
                        final int n = elem.getDOF((ll + ii) % 3).number;
                        final CurrentModel2DData ncmd = dof_currentdata[n];
                        if (ncmd.totaldepth > CurrentModel2D.WATT) {
                            final SedimentModel2DData nsmd = dof_data[n];
                            final double w = isOpenBoundary(ncmd) ? 0.01 : 0.1;
                            if (extrapolateZ)
                                z -= (z - nsmd.z) * w;
                            if (extrapolateC)
                                sC -= (sC - nsmd.sC) * w;
                        }
                    }
                    break;
                }
            }
        }
        if (extrapolateZ) {
            smd.z = Math.min(z, smd.zh); // nicht unter den nichterodierbaren Horizont
            if (!basedOnCurrentModel3D)
                cmd.setBottomLevel(smd.z);
        }
        if (extrapolateC)
            smd.sC = Math.max(0., sC);
    }

    // ------------------------------------------------------------------------
    // genData
    // ------------------------------------------------------------------------
    @Override
    public ModelData genData(DOF dof) {
        SedimentModel2DData data = (withSoilModel3DData ? new SoilModel3DData() : new SedimentModel2DData());
        int dofnumber = dof.number;
        dof_data[dofnumber] = data;
        data.bottomslope = 1.;

        for (BoundaryCondition bcond : bsc) {
            if (dofnumber == bcond.pointnumber) {
                data.bconc = bcond.function;
                bsc.remove(bcond);
                break;
            }
        }

        for (BoundaryCondition bcond : bz) {
            if (dofnumber == bcond.pointnumber) {
                data.bz = bcond.function;
                bz.remove(bcond);
                break;
            }
        }

        for (BoundaryCondition bcond : bd50) {
            if (dofnumber == bcond.pointnumber) {
                data.bd50 = bcond.function;
                bd50.remove(bcond);
                break;
            }
        }

        return data;
    }

    /**
     * the method readMaxErosion read the datas for maxerosion depth
     * from a JanetBinary-file named filename
     * 
     * @param nam name of the file to be open
     */
    private double[] readMaxErosionFromJanetBinAsdoubleArray(String filename) {
        double[] rvalue = null;

        @SuppressWarnings("unused")
        int anzAttributes = 0;
        @SuppressWarnings("unused")
        double x, y, dz;

        boolean hasValidValues = true;
        @SuppressWarnings("unused")
        int nr;
        @SuppressWarnings("unused")
        short status, kennung;
        @SuppressWarnings("unused")
        int anzPolys, anzEdges, anzPoints = 0, pointsize, trisize, swapMode;
        @SuppressWarnings("unused")
        short sets;
        @SuppressWarnings("unused")
        boolean active, protectBorder, protectConstraints, noPolygon, inPolygon, makeHoles, processFlagsActive;
        @SuppressWarnings("unused")
        boolean noZoom, inZoom, noActive, processActive, processSelected, inPolygonProp, inZoomProp, protectInnerPoints;
        @SuppressWarnings("unused")
        boolean noSelected, closed;
        @SuppressWarnings("unused")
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

            if (version < 1.79)
                read_status_byte = true;

            System.out.println("\tRead MaxErosionDepth-File from " + filename);

            // zunaechst den FileHeader lesen
            boolean writePointNumbers = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writePointAttributes = bin_in.fbinreadboolean();
            anzAttributes = bin_in.fbinreadint();
            boolean writePointStatus = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeConstraintPolygons = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeConstraintEdges = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElements = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElementNumbers = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeElementKennung = bin_in.fbinreadboolean();
            @SuppressWarnings("unused")
            boolean writeAlphaTestRadius = bin_in.fbinreadboolean();

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitetr mit diskreten Kantentiefen vor??
            @SuppressWarnings("unused")
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            rvalue = new double[anzk];
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers)
                        nr = bin_in.fbinreadint();
                    else
                        nr = i;

                    // x,y,s lesen
                    x = bin_in.fbinreaddouble();
                    y = bin_in.fbinreaddouble();
                    dz = bin_in.fbinreaddouble(); // -> dz
                    rvalue[i] = dz;
                    // Plausibilitaetskontrolle
                    if (Double.isNaN(dz) || dz < 0.)
                        hasValidValues = false;

                    // Status-Flag lesen
                    if (writePointStatus)
                        bin_in.fbinreadshort();

                }

                // Abbruch, wenn Netz nicht ok!
                if (!hasValidValues) {
                    System.out.println("***                     WARNUNG                                ***");
                    System.out.println("***   Ueberpruefen Sie die maximalen erodierbaren Tiefen des   ***");
                    System.out.println("***   MaxErosionsnetzes. Das verwendetet Netz hat              ***");
                    System.out.println("***   Knoten mit negativen oder nicht definierten              ***");
                    System.out.println("***   maximalen erodierbaren Tiefen!                           ***");
                    System.out.println("***   Die Simulation wird fortgesetzt                          ***");
                    System.exit(0);
                }

            } else {
                System.out.println("system und maxerosion.jbf different number of nodes");
                System.exit(0);
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der MaxErosion-Datei!");
            System.exit(0);
        }
        return rvalue;
    }

    /**
     * the method readDuneHightFromSysDat read the DuneHight
     * from a sysdat-file named filename
     * 
     * @param filename name of the file to be open
     */
    public void readDuneHightFromSysDat(String filename) {
        int knoten_nr;

        @SuppressWarnings("unused")
        double x, y, dh;

        String line;

        try {
            FileIO systemfile = new FileIO();
            systemfile.fopen(filename, FileIO.input, 'C');

            System.out.println("\tReading DuneHight-File (in TiCAD-System.Dat-Format): " + filename);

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

            if (rand_knoten < 0 || rand_knoten > 10000000 || gebiets_knoten < 0 || gebiets_knoten > 10000000)
                throw new Exception("Fehler");

            if ((rand_knoten + gebiets_knoten) != fenet.getNumberofDOFs()) {
                System.out.println("system und duneHight.dat different number of nodes");
                System.exit(0);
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
                        dh = Double.parseDouble(strto.nextToken());
                    } catch (NumberFormatException ex) {
                        dh = Double.NaN;
                    }

                    if (Double.isNaN(dh) || dh < 0) {

                        System.out.println("");

                        System.out.println(
                                "********************************       ERROR         ***********************************");
                        System.out.println("Invalid DuneHight-value (dz=NaN or dz<0.0) in DuneHight-File: <" + filename
                                + "> node number <" + p_count + ">");
                        System.out.println("To correct this problem ensure that node nr <" + p_count
                                + "> has a correct floating point (greater zero)");
                        System.out.println("DuneHight value");
                        System.out.println(
                                "*****************************************************************************************");
                        System.out.println("");
                        System.exit(0);
                    }
                    SedimentModel2DData smd = dof_data[knoten_nr];
                    smd.duneHeight = dh;
                    CurrentModel2DData currentmodeldata = dof_currentdata[knoten_nr];
                    double dunehight = SedimentModel2DData.getvanRijnDuneHeight(smd.d50,
                            PhysicalParameters.RHO_WATER * smd.bedDragCoeff * currentmodeldata.cv,
                            currentmodeldata.totaldepth, smd.bottomslope);
                    double dhSource = smd.duneHeight / Math.max(0.01, Math.max(dunehight, smd.duneHeight));
                    smd.duneLength = SedimentModel2DData.getFlemmingDuneLength(dunehight) * dhSource;
                    smd.duneLengthX = smd.duneLength * currentmodeldata.u / (Math.max(currentmodeldata.cv, 0.001));
                    smd.duneLengthY = smd.duneLength * currentmodeldata.v / (Math.max(currentmodeldata.cv, 0.001));

                    p_count++;
                }

            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der duneHight-Datei!");
            System.exit(0);
        }
        updateInitialBedShearStress();
    }

    /**
     * the method readDuneHightFromJanetBin read the datas for DuneHight
     * from a JanetBinary-file named filename
     * 
     * @param filename name of the file to be open
     */

    @SuppressWarnings("unused")
    public void readDuneHightFromJanetBin(String filename) {
        int anzAttributes = 0;
        double x, y, dh;
        boolean hasValidValues = true;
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

            if (version < 1.79)
                read_status_byte = true;

            System.out.println("\tRead duneHight-File from " + filename);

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
                    if (writePointNumbers)
                        nr = bin_in.fbinreadint();
                    else
                        nr = i;

                    // x,y,s lesen
                    x = bin_in.fbinreaddouble();
                    y = bin_in.fbinreaddouble();
                    dh = bin_in.fbinreaddouble();

                    // Plausibilitaetskontrolle
                    if (Double.isNaN(dh) || dh < 0.)
                        hasValidValues = false;

                    SedimentModel2DData smd = dof_data[nr];
                    smd.duneHeight = dh;
                    CurrentModel2DData currentmodeldata = dof_currentdata[nr];
                    double dunehight = SedimentModel2DData.getvanRijnDuneHeight(smd.d50,
                            PhysicalParameters.RHO_WATER * smd.bedDragCoeff * currentmodeldata.cv,
                            currentmodeldata.totaldepth, smd.bottomslope);
                    double dhSource = smd.duneHeight / Math.max(0.01, Math.max(dunehight, smd.duneHeight));
                    final double dunelength = SedimentModel2DData.getFlemmingDuneLength(dunehight) * dhSource;
                    smd.duneLengthX = dunelength * currentmodeldata.u / (Math.max(currentmodeldata.cv, 0.001));
                    smd.duneLengthY = dunelength * currentmodeldata.v / (Math.max(currentmodeldata.cv, 0.001));

                    // Status-Flag lesen
                    if (writePointStatus)
                        bin_in.fbinreadshort();
                }

                // Abbruch, wenn Netz nicht ok!
                if (!hasValidValues) {
                    System.out.println("***                     WARNUNG                                ***");
                    System.out.println("***   Ueberpruefen Sie die duneHight des   ***");
                    System.out.println("***   duneHight-Netzes. Das verwendetet Netz hat              ***");
                    System.out.println("***   Knoten mit negativen oder nicht definierten              ***");
                    System.out.println("***   Werten !                           ***");
                    System.out.println("***   Die Simulation wird fortgesetzt                          ***");
                    System.exit(0);
                }

            } else {
                System.out.println("system und duneHight.jbf different number of nodes");
                System.exit(0);
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der MaxErosion-Datei!");
            System.exit(0);
        }
        updateInitialBedShearStress();
    }

    /**
     * kann sowohl marina soilModelResultfiles als auch SubSurfaceSedimentFiles
     * lesen
     */
    private void readInitalSedimentParameterFromCSV(String singleSSPFileName) {
        // new String[] {"nodenumber ; x ; y ; z [m] in depth ; dmax [mm] ; d50 [mm] ;
        // dmin [mm] ; meanInitialSorting ; porosity ; consolidation ; time [s] since
        // 01.01.1970 ; Datum"};

        try {
            FileIO systemfile = new FileIO();
            systemfile.fopen(singleSSPFileName, FileIO.input, FileIO.noCommentChar);

            System.out.println("\tReading SedimentParameterFromCSV (in MarinaCSV-Format): " + singleSSPFileName);

            final String header = systemfile.freadLine(); // Header
            if (!header.contains(
                    "nodenumber ; x ; y ; z [m] in depth ; dmax [mm] ; d50 [mm] ; dmin [mm] ; meanInitialSorting ; porosity ; consolidation")) {
                System.out.println("Header in der MarinaCSV entspricht nicht dem erwarteten!");
                System.exit(0);
            }

            String line = systemfile.freadLine();
            while (line != null) {
                String[] seperated = line.split(";");
                int nodeNumber = Integer.parseInt(seperated[0].trim());
                SedimentModel2DData smd = dof_data[nodeNumber];
                smd.setProperties(line);
                line = systemfile.freadLine();
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der SedimentParameterFromCSV-Datei!");
            System.exit(0);
        }
    }

    /**
     * the method readInitalSortingFromXF4 read the datas for value from a
     * sysdat-file named filename
     * 
     * @param filename  name of the file to be open
     * @param initValue Konstante die Anzeigt welcher Wert initalisiert werden soll
     */
    private void readInitalValueFromXF4(String filename, InitialValues initValue) {

        double value;

        String line;

        try {
            FileIO systemfile = new FileIO();
            systemfile.fopen(filename, FileIO.input, 'C');

            System.out.println("\tReading " + initValue + "-File (in TiCAD-System.Dat-Format): " + filename);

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

            if (rand_knoten < 0 || gebiets_knoten < 0)
                throw new Exception("Fehler");

            if (fenet.getNumberofDOFs() != (rand_knoten + gebiets_knoten)) {
                System.out.println("!! FE-Mesh and " + initValue + "-File have different number of nodes !!");
                System.exit(0);
            }

            // Knoten einlesen
            int p_count = 0;
            while (p_count < (rand_knoten + gebiets_knoten)) {
                line = systemfile.freadLine();
                strto = new StringTokenizer(line, " \t\n\r\f,");

                if (!line.startsWith("C")) {
                    final int nr = Integer.parseInt(strto.nextToken());
                    /* final double x=Double.parseDouble( */strto.nextToken()/* ) */;
                    // parse x
                    /* final double y=Double.parseDouble( */strto.nextToken()/* ) */; // parse y
                    try {
                        value = Double.parseDouble(strto.nextToken());
                        switch (initValue) { // D50,DMIN,DMAX,SORTING, MAINTAINEDDEPTH, MAXEROSION, NOERODIBLEHORIZON
                            case SORTING:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].initialSorting = value;
                                break;
                            case D50:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].d50 = value / 1000.;
                                dof_data[nr].d50init = value / 1000.;
                                break;
                            case DMIN:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].dmin = value / 1000.;
                                break;
                            case DMAX:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].dmax = value / 1000.;
                                break;
                            case MAINTAINEDDEPTH:
                                dof_data[nr].maintainedDepth = value;
                                break;
                            case MAXEROSION: // nach unten positive
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                } {
                                DOF dof = fenet.getDOF(nr);
                                dof_data[nr].zh = dof.z + value;
                            }
                                break;
                            case NOERODIBLEHORIZON: {
                                DOF dof = fenet.getDOF(nr);
                                dof_data[nr].zh = Math.max(value, dof.z);
                            }
                                break;

                        }
                        p_count++;
                    } catch (NumberFormatException ex) {
                        System.out.println(
                                "********************************       ERROR         ***********************************");
                        System.out.println(ex);
                        System.out.println(
                                "*****************************************************************************************");
                        System.out.println("");
                        System.exit(0);
                    }
                }

            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der SedimentVarianz-Datei!");
            System.exit(0);
        }

    }

    /**
     * the method readInitalSortingFromJanetBin read the value
     * from a JanetBinary-file named filename
     * 
     * @param nam name of the file to be open
     */
    @SuppressWarnings("unused")
    private void readInitalValueFromJanetBin(String filename, InitialValues initValue) {
        int anzAttributes = 0;
        double x, y, value;

        boolean hasValidValues = true;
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

            if (version < 1.79)
                read_status_byte = true;

            System.out.println("\tReading " + initValue + "-File from " + filename);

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
            final boolean hasHeights = bin_in.fbinreadboolean(); // true = Hoehen, false = Tiefen

            // Layertyp ueberlesen
            int filetype = bin_in.fbinreadint();
            // liegt UnTRIM-Gitter mit diskreten Kantentiefen vor??
            boolean is_untrim = (filetype == 2);

            // Anzahl der Punkte lesen
            int anzk = bin_in.fbinreadint();
            if (anzk == fenet.getNumberofDOFs()) {

                // Punkte lesen
                for (int i = 0; i < anzk; i++) {
                    // Punktnummer lesen
                    if (writePointNumbers)
                        nr = bin_in.fbinreadint();
                    else
                        nr = i;

                    // x,y,s lesen
                    x = bin_in.fbinreaddouble();
                    y = bin_in.fbinreaddouble();
                    try {
                        value = bin_in.fbinreaddouble();
                        switch (initValue) { // D50,DMIN,DMAX,SORTING, MAINTAINEDDEPTH, MAXEROSION, NOERODIBLEHORIZON
                            case SORTING:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].initialSorting = value;
                                break;
                            case D50:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].d50 = value / 1000.;
                                dof_data[nr].d50init = value / 1000.;
                                break;
                            case DMIN:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].dmin = value / 1000.;
                                break;
                            case DMAX:
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                }
                                dof_data[nr].dmax = value / 1000.;
                                break;
                            case MAINTAINEDDEPTH:
                                if (hasHeights)
                                    value *= -1.; // wenn Hoehen dann auf Tiefen umrechnen
                                dof_data[nr].maintainedDepth = value;
                                break;
                            case MAXEROSION: // nach unten positive
                                if (value < 0.) {
                                    System.out.println("Value of " + initValue + " is negativ in File: <" + filename
                                            + "> at node number <" + nr + ">");
                                    throw new NumberFormatException("Value of " + initValue + " is negativ in File: <"
                                            + filename + "> at node number <" + nr + ">");
                                } {
                                DOF dof = fenet.getDOF(nr);
                                dof_data[nr].zh = dof.z + value;
                            }
                                break;
                            case NOERODIBLEHORIZON: {
                                if (hasHeights)
                                    value *= -1.; // wenn Hoehen dann auf Tiefen umrechnen
                                DOF dof = fenet.getDOF(nr);
                                dof_data[nr].zh = Math.max(value, dof.z);
                            }
                                break;

                        }
                    } catch (NumberFormatException ex) {
                        System.out.println(
                                "********************************       ERROR         ***********************************");
                        System.out.println(ex);
                        System.out.println(
                                "*****************************************************************************************");
                        System.out.println("");
                        System.exit(0);
                    }
                    // Status-Flag lesen
                    if (writePointStatus)
                        bin_in.fbinreadshort();
                }
            } else {
                System.out.println("system und" + filename + " different number of nodes");
                System.exit(0);
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.out.println("Fehler beim Lesen der SedimentVarianz-Datei!");
            System.exit(0);
        }
    }

    /**
     * Read the start solution from file
     * 
     * @param currentergPath file with simulation results
     * @param record         record in the file
     * @throws java.lang.Exception
     */
    public void readDuneParameterFromTicadErgFile(String currentergPath, int record) throws Exception {

        System.out.println("\tRead DuneParameter from result file " + currentergPath);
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
            int anzKnoten = inStream.readInt();
            if (fenet.getNumberofDOFs() != anzKnoten) {
                System.out.println("Die Datei mit den Startwerten hat eine andere Anzahl von Knoten");
                System.exit(1);
            }
            int anzr = inStream.readInt();
            int anzElemente = inStream.readInt();

            // Ueberlesen folgende Zeilen
            inStream.skip(9 * 4);

            // Ergebnismaske lesen und auswerten
            int ergMaske = inStream.readInt();
            int anzWerte = TicadIO.ergMaskeAuswerten(ergMaske);

            boolean None_gesetzt = ((ergMaske & TicadIO.HRES_NONE) == TicadIO.HRES_NONE);
            boolean Pos_gesetzt = ((ergMaske & TicadIO.HRES_POS) == TicadIO.HRES_POS);
            boolean Z_gesetzt = ((ergMaske & TicadIO.HRES_Z) == TicadIO.HRES_Z);
            boolean V_gesetzt = ((ergMaske & TicadIO.HRES_V) == TicadIO.HRES_V);
            boolean Q_gesetzt = ((ergMaske & TicadIO.HRES_Q) == TicadIO.HRES_Q);
            boolean C_gesetzt = ((ergMaske & TicadIO.HRES_H) == TicadIO.HRES_H);
            boolean D50_gesetzt = ((ergMaske & TicadIO.HRES_SALT) == TicadIO.HRES_SALT);
            boolean DUNEHight_gesetzt = ((ergMaske & TicadIO.HRES_EDDY) == TicadIO.HRES_EDDY);
            boolean DUNELength_gesetzt = ((ergMaske & TicadIO.HRES_SHEAR) == TicadIO.HRES_SHEAR);
            boolean V_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_V_SCAL) == TicadIO.HRES_V_SCAL);
            boolean Q_SCAL_gesetzt = ((ergMaske & TicadIO.HRES_Q_SCAL) == TicadIO.HRES_Q_SCAL);
            boolean AH_gesetzt = ((ergMaske & TicadIO.HRES_AH) == TicadIO.HRES_AH);

            inStream.readInt();

            // Elemente, Rand und Knoten Ueberlesen
            inStream.skip((anzElemente * 4L + anzr + 3L * anzKnoten) * 4L); // 4 Bytes je float und int

            // bis zum record-Satz springen
            inStream.skip((4L + anzKnoten * anzWerte * 4L) * record);

            inStream.readFloat(); // time
            for (int i = 0; i < fenet.getNumberofDOFs(); i++) {

                if (None_gesetzt)
                    inStream.skip(4);

                if (Pos_gesetzt)
                    inStream.skip(8); // HRES_POS: 2 float (x, y)

                if (Z_gesetzt) {
                    inStream.skip(4);
                }

                if (V_gesetzt)
                    inStream.skip(8);

                if (Q_gesetzt)
                    inStream.skip(8);

                if (C_gesetzt) {
                    inStream.skip(4);
                }

                if (D50_gesetzt) {
                    inStream.skip(4);
                }

                if (DUNEHight_gesetzt)
                    dof_data[i].duneHeight = Math.max(0., inStream.readFloat());

                if (DUNELength_gesetzt) {
                    dof_data[i].duneLengthX = inStream.readFloat();
                    dof_data[i].duneLengthY = inStream.readFloat();
                }

                if (V_SCAL_gesetzt)
                    inStream.skip(4);

                if (Q_SCAL_gesetzt)
                    inStream.skip(4);

                if (AH_gesetzt)
                    inStream.skip(4);
            }
        }
        updateInitialBedShearStress();
    }

    @Override
    public final void write_erg_xf() {
        try {
            xf_os.writeFloat((float) (time * morphFactor));

            for (DOF dof : fenet.getDOFs()) {
                SedimentModel2DData smd = dof_data[dof.number];
                if (MarinaXML.release) {
                    setBoundaryCondition(dof, time);
                }
                final double ergZ = smd.z; // Tiefe
                final double ergC = smd.sC * PhysicalParameters.RHO_SEDIM; // in kg/m^3 oder g/l
                double erg1 = smd.qsx + smd.bedloadVector[0];
                double erg2 = smd.qsy + smd.bedloadVector[1];
                erg1 *= 3600.;
                erg2 *= 3600.;
                xf_os.writeFloat((float) ergZ);
                xf_os.writeFloat((float) erg1); // in m^3/(mh)
                xf_os.writeFloat((float) erg2); // in m^3/(mh)
                xf_os.writeFloat((float) ergC); // in g/l
                xf_os.writeFloat((float) (smd.d50 * 1000.)); // in mm
                xf_os.writeFloat((float) (smd.duneHeight)); // in m
                xf_os.writeFloat((float) (smd.duneLengthX)); // in m
                xf_os.writeFloat((float) (smd.duneLengthY)); // in m
                xf_os.writeFloat((float) (smd.porosity * 100.)); // in %
            }
            xf_os.flush();

            // Schreibe die Schichdaten
            if (withSoilModel3DData && wrtInt % modulo == 0)
                writeSoilModel3DData2CVS();

        } catch (IOException e) {
            System.out.println(this.getClass() + "\n\ttime=" + time + "\n");
            e.printStackTrace();
            System.exit(0);
        }
        wrtInt++;
    }

    // ------------------------------------------------------------------------
    // getSourceSunk
    // ------------------------------------------------------------------------
    private double getSourceSunk(DOF dof, double actualC, double maximalC) {

        double diffC = maximalC - actualC; // positive: Erosion, negative: Sedimentation

        SedimentModel2DData smd = dof_data[dof.number];
        CurrentModel2DData cmd = dof_currentdata[dof.number];

        // nicht Null Wassertiefe
        double H = Math.max(cmd.totaldepth, SedimentModel2D.WATT);
        // Rouse-Zahl (in setBoundaryCondition bestimmt)
        final double P = smd.P;
        // Faktor f(P) nach van Rijn (1986): f = 1 + 0.3 * P^2
        double fP = 1.0 + 0.3 * P * P * (H / (H + 0.05));
        // Relaxationszeit (beeinflusst durch Turbulenz)
        final double Ts = H / (smd.wc * fP);

        double rvalue;

        if (diffC > 0.) { // Erosion

            // nicht mehr aufnehmen als ueber dem nicht erodierbarem Horizont vohanden ist
            diffC = min(diffC, max(0., 1. / SedimentModel2D.morphFactor * (smd.zh - smd.z) * (1. - smd.porosity)
                    / max(CurrentModel2D.WATT, cmd.totaldepth) * cmd.wlambda));

            rvalue = diffC / Ts;

        } else { // sedimentation

            rvalue = diffC / Ts;
            // weitere Daempfung durch Boeschungswinkel
            rvalue /= smd.bottomslope;

        }

        return rvalue;
    }

    @Override
    public ModelData genData(FElement felement) {
        FTriangle ele = (FTriangle) felement;
        SedimentElementData res = new SedimentElementData();
        // initalization
        res.bottomslope = ele.bottomslope;
        res.dzdx = ele.dzdx;
        res.dzdy = ele.dzdy;
        element_data[felement.number] = res;
        return res;
    }

    /**
     * Einleseroutine readBoundCond
     * liest die spezifizierten Datensaetze (Randbedingungen) in der
     * boundary_condition_key_mask
     * aus entsprechenden Randwertedatei (sedimentdat.rndwerte_name)
     * nach der jeweiligen Einleselogik (spezifiziert in sedimentdat.rndwerteReader)
     */
    public final void readBoundCond() {

        String[] boundary_condition_key_mask = new String[3];
        boundary_condition_key_mask[0] = BoundaryCondition.concentration_sediment; // in m^3/m^3
        boundary_condition_key_mask[1] = BoundaryCondition.bottom; // in m Tiefe
        boundary_condition_key_mask[2] = BoundaryCondition.d50; // in mm

        try {
            for (BoundaryCondition bc : sedimentdat.rndwerteReader
                    .readBoundaryConditions(boundary_condition_key_mask)) {
                if (bc.boundary_condition_key.equals(BoundaryCondition.concentration_sediment)) {
                    bsc.add(bc);
                }
                if (bc.boundary_condition_key.equals(BoundaryCondition.bottom)) {
                    bz.add(bc);
                }
                if (bc.boundary_condition_key.equals(BoundaryCondition.d50)) {
                    bd50.add(bc);
                }
            }
        } catch (Exception e) {
            System.exit(1);
        }
    } // end readBoundCond

    @Override
    public final void timeStep(double dt) {

        resultIsNaN = false;

        if (this.basedOnCurrentModel3D) {
            // update of Current2DDate based on the values of the Current3DModel
            for (DOF dof : fenet.getDOFs()) {
                CurrentModel3DData c3dData = CurrentModel3DData.extract(dof);
                int dofnumber = dof.number;
                dof_currentdata[dofnumber] = c3dData.getCurrentModel2DData(dof_currentdata[dofnumber]);
            }
            for (FElement felement : fenet.getFElements()) {
                FTriangle ele = (FTriangle) felement;
                element_currentdata[ele.number] = CurrentModel3DData.getCurrent2DElementData(ele,
                        element_currentdata[ele.number]);
            }
            // end of update
        }

        currentTimeStep = dt;
        setBoundaryConditions();

        // Aenderung des Schwebstoffvorrats h*sC seit dem letzten Zeitschritt bei festgehaltener Sohle
        final boolean firstStep = previousTimeStep == 0.0;
        Arrays.stream(fenet.getDOFs()).parallel().forEach(dof -> {
            final SedimentModel2DData smd = dof_data[dof.number];
            final CurrentModel2DData cmd = dof_currentdata[dof.number];
            final double depth = Math.max(0., cmd.totaldepth);
            smd.dhCdt = firstStep ? 0.
                    : (Math.max(0., depth - (smd.z - smd.zStorage)) * smd.sC - smd.hC) / dt;
            smd.hC = depth * smd.sC;
            smd.zStorage = smd.z;
        });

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
            final int j = dof.number;
            SedimentModel2DData smd = dof_data[j];
            CurrentModel2DData cmd = dof_currentdata[j];

            smd.bottomslope = smd._bottomslope / (dof.lumpedMass * 3.);
            smd._bottomslope = 0.;

            // Spiralstroemung (Delft3D): d(hI)/dt + div(h u I) = div(h D grad I) + h (I_e - I) / T_a, in der mit der
            // Kontinuitaetsgleichung aequivalenten Form dI/dt + u.grad I = (1/h) div(h D grad I) + (I_e - I) / T_a.
            // T_a = L_a / |u|, L_a = (1 - 2a) / (2 kappa^2 a) h, a = sqrt(g) / (kappa C) <= 1/2.
            // Advektion und Diffusion explizit, Relaxation implizit (stabil auch fuer T_a < dt).
            // Zusatzschubspannung (kinematisch, [m^2/s^2]) quer zur Stroemung:
            // tau_extra = BETA / ALPHA_SEC * bedDragCoeff * I * (-v, u) / |u|, d.h. tan(delta) = BETA / ALPHA_SEC * I / |u|
            {
                final double uu = cmd.cv; // cv wird in CurrentModel2DData.limitVelocity konsistent zu u, v gehalten
                final double iE = smd._secIe / dof.lumpedMass; // flaechengemittelt, teiltrockene Elemente tragen 0 bei
                if (smd._secWet && uu > 1.E-4 && cmd.totaldepth > 0.1) {
                    final double chezy = (cmd.cv > 0. && cmd.bottomFrictionCoefficient > 0.)
                            ? Math.sqrt(PhysicalParameters.G * cmd.cv / cmd.bottomFrictionCoefficient) : 0.;
                    final double a = (chezy > 0.)
                            ? Math.min(0.5, PhysicalParameters.sqrtG / PhysicalParameters.KARMANCONSTANT / chezy) : 0.5;
                    final double la = (1. - 2. * a)
                            / (2. * PhysicalParameters.KARMANCONSTANT * PhysicalParameters.KARMANCONSTANT * Math.max(a, 1.E-6))
                            * cmd.totaldepth;
                    final double tRel = la / uu;
                    if (cmd.inflowBoundaryCondition || previousTimeStep == 0.0 || tRel < 1.E-6) {
                        // Einlauf: eingelaufene Spiralstroemung; Start/Restart: Gleichgewicht statt Einschwingen von 0
                        smd.secI = iE;
                    } else {
                        final double adv = smd._secRes / dof.lumpedMass; // u.grad I (inkl. Stromliniendiffusion)
                        final double diff = smd._secDiffRes / dof.lumpedMass; // (1/h) div(h D grad I)
                        smd.secI = (smd.secI + dt * (iE / tRel - adv + diff)) / (1. + dt / tRel);
                    }
                    final double beta = ALPHA_STAR * 2. / (PhysicalParameters.KARMANCONSTANT * PhysicalParameters.KARMANCONSTANT)
                            * Math.max(0., 1. - PhysicalParameters.sqrtG / PhysicalParameters.KARMANCONSTANT / Math.max(chezy, 1.E-6));
                    final double tauN = beta / ALPHA_SEC * smd.bedDragCoeff * smd.secI; // [m^2/s^2]
                    smd.tau_bx_extra = -tauN * cmd.v / uu;
                    smd.tau_by_extra = tauN * cmd.u / uu;
                } else {
                    smd.secI = 0.;
                    smd.tau_bx_extra = 0.;
                    smd.tau_by_extra = 0.;
                }
                smd._secIe = 0.;
                smd._secRes = 0.;
                smd._secDiffRes = 0.;
                smd._secWet = false;
            }

            smd.rC /= dof.lumpedMass;
            smd.rCDiffusion /= dof.lumpedMass;
            smd.rZTransport /= dof.lumpedMass;

            smd.rZCorrect /= dof.lumpedMass;

            smd.isDeepest = smd._isDeepest;
            smd._isDeepest = true;

            smd.isHighest = smd._isHighest;
            smd._isHighest = true;

            // die Begrenzung der Fehlerkorrektur (tiefster / hoechster Knoten im Patch, nichterodierbarer bzw.
            // trockener Knoten) erfolgt volumentreu im Element, siehe corrZ in ElementApproximation

            // Variable Adams-Bashforth 2. Ordnung
            double rC = beta0 * smd.rC + beta1 * smd.dsCdt; // zusaetzlichen Stabilisierung in Anlehnung am expliziten
                                                            // Adams-Bashford 2. Ordnung mit variabler Schrittweite
            final double rCDiffusion = beta0 * smd.rCDiffusion + beta1 * smd.previousCDiffusionRate;
            double rZ = beta0 * smd.rZTransport + beta1 * smd.dzTransportdt;
            double rZCorrect = beta0 * smd.rZCorrect + beta1 * smd.dzCdt;
            rZ += rZCorrect;
            smd.dzCdt = rZCorrect;
            smd.rZCorrect = 0.;
            // Speicherterm der Exnergleichung knotenweise (> 0: Vorrat h*sC nimmt zu -> Erosion, z positiv nach
            // unten). Der diffusive Anteil der vorigen Konzentrationsaenderung wird
            // abgezogen: Er ist bereits durch div(-h D grad(c)) im totalen
            // Schwebstofffluss vertreten. Ohne diese Paarung wuerde reine
            // horizontale Schwebstoffdiffusion eine nichtphysikalische Sohlaenderung
            // erzeugen. Beide Terme werden bewusst um einen Schritt versetzt
            // behandelt, genau wie der vorhandene Rueckwaertsdifferenz-Speicherterm.
            rZ += (smd.dhCdt - Math.max(0., cmd.totaldepth) * smd.appliedCDiffusionRate)
                    / (1. - smd.porosity);

            smd.dzTransportdt = smd.rZTransport;
            smd.dsCdt = smd.rC;
            smd.previousCDiffusionRate = smd.rCDiffusion;

            double appliedCDiffusionRate = rCDiffusion;
            if ((cmd.totaldepth < smd.bound) && (rC > 0.)) {
                rC = 0.;
                appliedCDiffusionRate = 0.;
            }
            if (rC > 0.) {
                rC *= cmd.puddleLambda; // in Pfuetzen keine Zunahme der Konzentration
                appliedCDiffusionRate *= cmd.puddleLambda;
            }
            smd.appliedCDiffusionRate = appliedCDiffusionRate;

            // Quell- und Senkterm zur Anpassung der Gewaesserbettentwicklung
            // ich kenne den Zeitschritt und den morphologischen Faktor - kann also rZ so
            // anpassen, dass das neu z nicht ueber der Wasseroberflaeche liegt -> dies hat
            // auch eine Wirkung auf die Kornanpassung
            final double newZ = smd.z + dt * rZ * morphFactor;
            final double rZUnlimited = rZ;
            if (rZ < 0. && -newZ >= cmd.eta) // sedimentieren
                rZ = Math.min(0., (-cmd.eta - smd.z) / dt / morphFactor); // nur die Ablagerung kuerzen, nie erodieren
            // ich kenne den Zeitschritt und den morphologischen Faktor - kann also rZ so
            // anpassen, dass das neu z nicht unter dem nichterodierbaren Horizont liegt ->
            // dies hat auch eine Wirkung auf die Kornanpassung
            if (rZ > 0. && newZ > smd.zh) // erodieren
                rZ = (smd.zh - smd.z) / dt / morphFactor;

            // Massenerhaltung beim Begrenzen: was die Sohle nicht aufnehmen bzw. abgeben kann, soll auch die
            // Wassersaeule nicht verlieren bzw. gewinnen -> den Austausch h * sedimentSource in der
            // Konzentrationsgleichung um den gekuerzten Anteil verringern (hoechstens auf null). Ueber dhCdt im
            // naechsten Zeitschritt sieht die Sohle dann nur den tatsaechlich erfolgten Austausch.
            double sedimentSource = smd.sedimentSource;
            final double cut = rZUnlimited - rZ; // gleiches Vorzeichen wie rZUnlimited
            final double rZSource = Math.max(0., cmd.totaldepth) * sedimentSource / (1. - smd.porosity);
            if (cut != 0. && rZSource * cut > 0.)
                sedimentSource *= 1. - Math.min(1., cut / rZSource);

            smd.dzdt = rZ;

            // Am Knoten wird eine gewoehnliche Differentialgleichung
            // d ln(d50)/dt = d50Source -> d50(t) = d50(0) * exp(d50Source * t)
            // Quell- und Senkterm zur Anpassung des d50 als Rate von ln(d50) [1/s] (entspricht d50Source / d50)
            double d50Source = (1. - smd.porosity) * rZ / smd.bottomslope * smd.initialSorting;
            if (rZ < 0.) { // sedimentation
                d50Source *= (1. - smd.dmin / smd.d50) / (1. - smd.dmin / smd.d50init);
            } else { // erosion
                d50Source *= (1. - smd.d50 / smd.dmax) / (1. - smd.d50init / smd.dmax);
            }
            // exakt fuer konstante Rate: hin und zurueck ergibt wieder d50, d50 bleibt positiv
            smd.setD50(smd.d50 * Math.exp(dt * d50Source * morphFactor));

            smd.z += dt * rZ * morphFactor;
            cmd.setBottomLevel(smd.z);

            smd.sC += dt * (rC + sedimentSource);
            /* prevention of negative concentration */
            if (smd.sC < 0.)
                smd.sC = 0.;
            /* prevention of saturated concentration m**3/m**3 */
            if (smd.sC > .5)
                smd.sC = 0.5;

            double tauBx = cmd.tauBx;
            double tauBy = cmd.tauBy;
            final double waveBreaking; // energyloss by wavebreaking
            WaveHYPModel2DData wmd = WaveHYPModel2DData.extract(dof);
            if (wmd != null) {
                double twX = wmd.taubX / 2.; // ! Wave induced mean bottomshearstress = maximal bottomshearstress / 2. !
                double twY = wmd.taubY / 2.;
                // umdrehen der Richtung, wenn notwendig
                if (scalarProduct(tauBx, tauBy, twX, twY) < 0) {
                    twX *= -1.;
                    twY *= -1.;
                }
                tauBx += twX;
                tauBy += twY;
                waveBreaking = wmd.epsilon_b;
            } else {
                waveBreaking = 0.;
            }
            final double taub = Math.hypot(tauBx, tauBy);

            // Bodenformen 
            // Yalin, vanRijn, Yalin80
            double predictedDuneHeight = min(smd.getYalinDuneHeight(taub, cmd.totaldepth), max(0., smd.zh - smd.z)); // kann nicht hoeher sein, als das ueber dem erodierbaren Horizont verfuegbare Material
            if (rZ > 0)
                predictedDuneHeight /= (1. + rZ); // bei starker Erosion verschwinden Bodenformen
            predictedDuneHeight /= (1. + waveBreaking); // bei wavebreaking verschwinden Bodenformen
            predictedDuneHeight /= smd.bottomslope; // bei steilen Gradienten verschwinden Bodenformen

            double dhSource = ((predictedDuneHeight - smd.duneHeight) > 0)
                    ? 1. / PhysicalParameters.G
                            * Math.min(smd.bedload, (predictedDuneHeight - smd.duneHeight))
                            / smd.bottomslope
                    : (taub + waveBreaking) / 86400 * smd.bottomslope * (predictedDuneHeight - smd.duneHeight);

            if (dhSource > 0) {
                dhSource /= (1. + Math.abs(rZ)); // bei starker Bodenevolution kleineres Anwachsen der Duehnenhoehe
                smd.duneHeight += dhSource * dt * morphFactor;
                smd.duneHeight = Math.min(smd.duneHeight, predictedDuneHeight);
            } else {
                dhSource *= (1. + Math.abs(rZ)); // bei starker Bodenevolution schnellere Abnahme der Duehnenhoehe
                smd.duneHeight += dhSource * dt * morphFactor;
                smd.duneHeight = Math.max(smd.duneHeight, 0.);
            }
            smd.duneHeight = min(smd.duneHeight, max(0., smd.zh - smd.z)); // kann nicht hoeher sein, als das ueber dem erodierbaren Horizont verfuegbare Meterial
            if (smd.duneHeight <= 0.) {
                smd.duneHeight = 0.;
                smd.duneLengthX = 0.;
                smd.duneLengthY = 0.;
            } else if (smd.bedload > 0. && taub > 1.E-10) {
                // Laenge und Richtung der Duene passen sich in der Umbauzeit T an, in der das Geschiebe das Volumen der
                // Duene (dreieckig, H * L / 2 je Laenge L) einmal umlagert: T = (1 - n) * H * L / (2 * q_b).
                // Kleine Duenen folgen der Hoehe nahezu sofort, grosze traege; ohne Geschiebe bleibt die Duene liegen.
                // Ziellaenge aus der aktuellen Hoehe (Steilheit 0.02), begrenzt durch die Wassertiefe (7.3 h, van Rijn)
                final double predictedDuneLength = SedimentModel2DData.getDuneLength(smd.duneHeight, cmd.totaldepth);
                final double rebuildTime = (1. - smd.porosity) * smd.duneHeight * predictedDuneLength / (2. * smd.bedload); // [s]
                final double w = -Math.expm1(-dt * morphFactor / rebuildTime); // exakte Loesung der Relaxation, 0 < w <= 1
                // umdrehen der Richtung, wenn notwendig
                if (scalarProduct(tauBx, tauBy, smd.duneLengthX, smd.duneLengthY) < 0) {
                    smd.duneLengthX *= -1;
                    smd.duneLengthY *= -1;
                }
                smd.duneLengthX += w * (predictedDuneLength * tauBx / taub - smd.duneLengthX);
                smd.duneLengthY += w * (predictedDuneLength * tauBy / taub - smd.duneLengthY);
            }

            if (withSoilModel3DData) {
                ((SoilModel3DData) smd).timeStep(this.time, dt, morphFactor);
            }
            boolean rIsNaN = Double.isNaN(rZ) || Double.isNaN(rC);
            if (rIsNaN) {
                System.out.println(
                        "SedimentTransportModel is NaN bei " + j + " dzdt=" + rZ + " DCdt=" + rC + " d50=" + smd.d50);
            }
            resultIsNaN |= rIsNaN;
        });

        // Aktualisiere den vorherigen Zeitschritt für das gesamte Modell
        this.previousTimeStep = dt;
        this.time += dt;

        if (resultIsNaN) {
            System.out.println("Time=" + this.time + " and timestep is" + dt);
            write_erg_xf();
            try {
                xf_os.close();
            } catch (IOException e) {
            }
            System.exit(0);
        }
    }

    private double scalarProduct(double v1x, double v1y, double v2x, double v2y) {
        return v1x * v2x + v1y * v2y;
    }
}
