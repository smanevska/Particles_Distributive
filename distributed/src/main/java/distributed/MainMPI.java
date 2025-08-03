package distributed;

import mpi.*;
import java.util.*;

public class MainMPI {
    static final int PARTICLE_SIZE=5;
    public static void main(String[] args) throws Exception{
        MPI.Init(args);
        int rank=MPI.COMM_WORLD.Rank();
        int size= MPI.COMM_WORLD.Size();

        Logger.log("MPI initialized.", LogLevel.Status,rank);
        int numParticles =-1;
        int totalCycles= -1;
        if (rank == 0) {
            List<Integer> parsed = new ArrayList<>();
            for (String arg : args) {
                try {
                    parsed.add(Integer.parseInt(arg));
                }catch (NumberFormatException ignored) {}
            }
            if (parsed.size() < 2) {
                Logger.log("Need two integer parameters: numParticles totalCycles", LogLevel.Error, rank);
                MPI.Finalize();
                return;
            }
            numParticles = parsed.get(parsed.size() - 2);
            totalCycles = parsed.get(parsed.size() - 1);
            Logger.log("Starting with numParticles=" + numParticles + ", totalCycles=" + totalCycles, LogLevel.Status, rank);
        }
        int[] params = new int[2];
        if (rank == 0) {
            params[0] = numParticles;
            params[1] = totalCycles;
        }
        MPI.COMM_WORLD.Bcast(params, 0, 2, MPI.INT, 0);
        numParticles = params[0];
        totalCycles = params[1];
        Logger.log("Received broadcast parameters ", LogLevel.Status, rank) ;

        double[] allParticleData = null;
        if (rank==0) {
            Logger.log("Generating particles...", LogLevel.Status, rank) ;
            List<Particle> particles = generateParticles(numParticles);
            allParticleData = new double[numParticles * PARTICLE_SIZE] ;
            for (int i = 0; i < numParticles; i++) {
                Particle p = particles.get(i);
                int base = i * PARTICLE_SIZE;
                allParticleData[base] = p.pos[0];
                allParticleData[base+1]= p.pos[1];
                allParticleData[base+ 2]= p.vel[0] ;
                allParticleData[base+3] =p.vel[1];
                allParticleData[base+4] = p.charge;
            }
            Logger.log("Particles generated and serialized", LogLevel.Success, rank);
        }
        int baseChunk = numParticles / size;
        int remainder =numParticles % size;

        int[] sendCounts = new int[size];
        int[] displs = new int[size];
        int offset = 0;
        for (int i = 0; i < size; i++) {
            int count = baseChunk + (i < remainder ? 1 : 0);
            sendCounts[i] = count * PARTICLE_SIZE;
            displs[i] = offset * PARTICLE_SIZE;
            offset+=count;
        }
        int recvCount = sendCounts[rank];
        double[] localParticles=new double[recvCount];

        Logger.log("Scattering particle data", LogLevel.Status, rank);
        MPI.COMM_WORLD.Scatterv(allParticleData, 0, sendCounts, displs, MPI.DOUBLE,
                localParticles, 0, recvCount, MPI.DOUBLE, 0);

        int localParticleCount=recvCount/PARTICLE_SIZE;
        Particle[] localParticleObjs = new Particle[localParticleCount];
        for (int i = 0; i < localParticleCount; i++){
            int base =i *PARTICLE_SIZE;
            localParticleObjs[i] = new Particle(
                    new double[]{localParticles[base], localParticles[base + 1]},
                    new double[]{localParticles[base + 2], localParticles[base + 3]},
                    localParticles[base + 4]
            );
        }

        Logger.log("Local particles initialized ",LogLevel.Debug,rank);

        double[] charges = new double[numParticles];
        if (rank == 0) {
            for (int i = 0;i < numParticles;i++) {
                charges[i] = allParticleData[i * PARTICLE_SIZE + 4];
            }
        }
        MPI.COMM_WORLD.Bcast(charges, 0, numParticles, MPI.DOUBLE, 0);
        Logger.log("Charges broadcasted", LogLevel.Debug, rank);

        double[] localPositions = new double[localParticleCount * 2];
        int[] posCounts =new int[size];
        int[] posDispls =new int[size];
        offset=0;
        for (int i = 0; i<size; i++) {
            int count = sendCounts[i]/PARTICLE_SIZE;
            posCounts[i] = count*2;
            posDispls[i] = offset*2;
            offset += count;
        }

        double[] gatheredPositions = new double[numParticles * 2];
        Logger.log("Starting simulation cycles", LogLevel.Status,rank);

        long startTime = System.nanoTime();
        for (int cycle = 0; cycle < totalCycles; cycle++) {
            for (int i = 0; i < localParticleCount; i++) {
                localPositions[2 * i] = localParticleObjs[i].pos[0];
                localPositions[2 * i +1] =localParticleObjs[i].pos[1];
            }

            MPI.COMM_WORLD.Allgatherv(localPositions, 0, localParticleCount * 2, MPI.DOUBLE,
                    gatheredPositions, 0, posCounts, posDispls, MPI.DOUBLE);

            for (int i = 0; i < localParticleCount; i++) {
                Particle p = localParticleObjs[i];
                double[] force = Physics.wallForce(p);
                int globalIndex = (displs[rank] / PARTICLE_SIZE) + i;
                double cutoff=100.0;
                for (int j = 0; j < numParticles; j++) {
                    if (j == globalIndex) continue;
                    double dx = gatheredPositions[2 * j] - p.pos[0];
                    double dy = gatheredPositions[2 *j + 1] - p.pos[1];
                    double distSq = dx * dx + dy * dy + 1e-5;

                    if (distSq > cutoff * cutoff) continue;
                    double dist = Math.sqrt(distSq);
                    double forceMag = Math.abs(p.charge * charges[j]) / distSq;
                    if (p.charge * charges[j]>0) {
                        force[0] -= forceMag * dx/ dist;
                        force[1] -= forceMag * dy /dist;
                    } else {
                        force[0] += forceMag * dx / dist;
                        force[1] += forceMag * dy / dist ;
                    }
                }
                p.vel[0] += force[0] *Physics.dt;
                p.vel[1] += force[1] * Physics.dt;
                p.pos[0] += p.vel[0] * Physics.dt;
                p.pos[1] += p.vel[1] * Physics.dt;
            }
            if (rank == 0 && cycle % 100 == 0) {
                Particle p = localParticleObjs[0];
                System.out.flush();
                Logger.log(String.format("Cycle %d: Particle 0 pos=(%.2f, %.2f)", cycle, p.pos[0], p.pos[1]), LogLevel.Debug,rank);
            }

            if ((cycle + 1)%1000 == 0 || cycle == totalCycles - 1) {
                Logger.log("Completed cycle " + (cycle + 1) + "/" + totalCycles,LogLevel.Debug, rank);
            }
        }
        long totalTime = System.nanoTime() - startTime;
        double seconds = totalTime / 1_000_000_000.0;

        double[] localTime = new double[]{seconds};
        double[] allTimes = new double[size];
        MPI.COMM_WORLD.Gather(localTime,0,1, MPI.DOUBLE, allTimes,0,1,MPI.DOUBLE, 0);

        if (rank == 0){
            Logger.log("Simulation times per rank:", LogLevel.Status,rank);
            double total = 0 ;
            for (int i = 0; i < size; i++){
                Logger.log(String.format("  Rank %d: %.3f seconds", i, allTimes[i]),LogLevel.Status, rank);
                total += allTimes[i];
            }
            Logger.log(String.format("Average time: %.3f seconds", total / size),LogLevel.Status, rank);
            Logger.log("Simulation completed",LogLevel.Success, rank);
        }
        Logger.log("Finalizing MPI",LogLevel.Status, rank);
        MPI.Finalize();
    }
    private static List<Particle> generateParticles(int count){
        Random rand = new Random(42);
        List<Particle> particles = new ArrayList<>();
        double minDist =5;

        for(int i = 0; i<count; i++){
            double[]pos;
            boolean valid;
            do{
                pos =new double[]{rand.nextDouble()*Physics.width,rand.nextDouble() *Physics.height};
                valid =true;
                for (Particle p : particles){
                    double dx = p.pos[0] - pos[0];
                    double dy = p.pos[1] - pos[1];
                    if (Math.sqrt(dx * dx + dy * dy) < minDist) {
                        valid = false;
                        break;
                    }
                }
            } while(!valid);
            double[] vel = {rand.nextDouble() *2-1, rand.nextDouble() * 2 - 1};
            double charge = rand.nextBoolean() ?1.0 : -1.0;
            particles.add(new Particle(pos,vel,charge));
        }
        return particles;
    }
}
