package distributed;

// particle class
public class Particle {
    double[]pos;
    double[] vel;
    double charge;

    public Particle(double[] pos, double[] vel, double charge){
        this.pos = pos ;
        this.vel =vel;
        this.charge =charge;
    }
}
