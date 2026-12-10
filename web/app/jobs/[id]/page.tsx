import { redirect } from "next/navigation";
import { currentUser } from "@/lib/auth";
import JobView from "./job-view";

export default async function Page({ params }: { params: Promise<{ id: string }> }) {
  if (!(await currentUser())) redirect("/");
  const { id } = await params;
  return <JobView id={id} />;
}
