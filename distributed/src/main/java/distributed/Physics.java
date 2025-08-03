package distributed;

public class Physics{
    static final double dt=0.01;
    static final double width=800;
    static final double height=600;
    static final double wallCharge=5000.0;

    static double[] wallForce(Particle p){
        double[] f = new double[2];
        double x= p.pos[0];
        double y=p.pos[1];
        double eps=1e-3;
        // Wall repulsion
        f[0]+=wallCharge / Math.pow(x + eps,2);   // left
        f[0]-=wallCharge / Math.pow(width - x + eps, 2);    // right
        f[1]+=wallCharge / Math.pow(y + eps, 2);  // top
        f[1]-= wallCharge / Math.pow(height - y + eps, 2);   // bottom
        return f;
    }
}
